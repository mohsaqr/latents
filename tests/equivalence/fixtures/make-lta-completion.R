# Writes the stored references of test-lta-completion.R from the runs of the
# kit equivalence/lta-completion/ (its README.md), and copies the kit's data
# to tests/equivalence/data/lta-completion-<case>.csv:
#
#   fixtures/lta-completion-mplus.json        Mplus 9.1.1 Demo, ML with the
#       observed information: `partial` (u1's thresholds free at each
#       occasion), `direct` (u3 ON z, one effect) and `mixture` (a mixture of
#       two Markov chains written as an LTA with perfectly measured states,
#       c ON x1). Tables `fit` (case, log likelihood, free parameters),
#       `thresholds` (case, occasion, class, item, estimate, se), `direct`
#       (estimate, se) and `cluster` (the logit of c#1 against c#2: term,
#       estimate, se).
#   fixtures/lta-completion-latentgold.json   Latent GOLD 6.1 syntax:
#       `markov` and `mixture` (perfect measurement, b~err fixed at -100),
#       `decode` and `gaussian`. Tables `fit`, `cluster` (the logit of
#       Cluster 2 against Cluster 1: term, estimate, se), `gaussian` (State,
#       intercept of y, effect of z, its se) and `decode_means` (State, mean
#       of y1).
#   fixtures/lta-completion-latentgold-forward.csv   the `decode` run's
#       `classification=forward` output (id, fState#1, fState#2), one row per
#       observation in data order; provenance in its sidecar.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-lta-completion.R

kit <- file.path("equivalence", "lta-completion")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "equivalence/lta-completion is restored and run" =
            file.exists(file.path(kit, "latentgold", "decode-forward.txt")))
fixture_dir <- file.path("tests", "equivalence", "fixtures")
data_dir <- file.path("tests", "equivalence", "data")
generated_by <- "tests/equivalence/fixtures/make-lta-completion.R"
generated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
cases <- c("partial", "direct", "mixture", "decode", "gaussian")
data_files <- stats::setNames(file.path(data_dir, sprintf("lta-completion-%s.csv", cases)), cases)
invisible(file.copy(file.path(kit, "data", paste0(cases, ".csv")), data_files, overwrite = TRUE))
input <- function(case) {
  list(path = unname(data_files[case]), sha256 = unname(tools::sha256sum(data_files[case])))
}

# --- Mplus ----------------------------------------------------------------

mplus_lines <- function(case) readLines(file.path(kit, "mplus", paste0(case, ".out")))
mplus_statistic <- function(lines, pattern) {
  as.numeric(sub("^.* (-?[0-9.]+)$", "\\1", trimws(grep(pattern, lines, value = TRUE)[[1L]])))
}
mplus_fit <- do.call(rbind, lapply(c("partial", "direct", "mixture"), function(case) {
  lines <- mplus_lines(case)
  data.frame(case = case, log_likelihood = mplus_statistic(lines, "H0 Value"),
             n_parameters = mplus_statistic(lines, "Number of Free Parameters"))
}))
# Thresholds of `partial`: "Latent Class C<t>#<k>" then "U<i><t>$1" rows.
partial <- mplus_lines("partial")
block <- partial[grep("^MODEL RESULTS$", partial):grep("^QUALITY OF NUMERICAL", partial)]
class_line <- regmatches(block, regexec("^Latent Class C([0-9])#([0-9])$", block))
current <- Reduce(function(previous, x) if (length(x)) x[2:3] else previous, class_line,
                  accumulate = TRUE, init = c(NA, NA))[-1L]
rows <- regmatches(block, regexec(
  "^ {4}U([0-9])([0-9])\\$1 +(-?[0-9.]+) +(-?[0-9.]+) +", block))
taken <- which(lengths(rows) > 0L)
thresholds <- data.frame(
  case = "partial",
  occasion = as.integer(vapply(rows[taken], `[[`, "", 3L)),
  class = as.integer(vapply(current[taken], `[[`, "", 2L)),
  item = paste0("u", vapply(rows[taken], `[[`, "", 2L)),
  estimate = as.numeric(vapply(rows[taken], `[[`, "", 4L)),
  se = as.numeric(vapply(rows[taken], `[[`, "", 5L)))
direct_lines <- mplus_lines("direct")
direct_row <- grep("^ {4}Z1 ", direct_lines, value = TRUE)[[1L]]
direct_values <- as.numeric(strsplit(trimws(direct_row), " +")[[1L]][2:3])
mixture_lines <- mplus_lines("mixture")
mixture_value <- function(pattern, after) {
  start <- grep(after, mixture_lines)[[1L]]
  row <- grep(pattern, mixture_lines)
  row <- row[row > start][[1L]]
  as.numeric(strsplit(trimws(mixture_lines[row]), " +")[[1L]][2:3])
}
slope <- mixture_value("^ {4}X1 ", "^ C#1 +ON$")
intercept <- mixture_value("^ {4}C#1 ", "^ Intercepts$")
mplus <- list(
  fit = mplus_fit, thresholds = thresholds,
  direct = data.frame(case = "direct", estimate = direct_values[1L], se = direct_values[2L]),
  cluster = data.frame(term = c("(Intercept)", "x"), estimate = c(intercept[1L], slope[1L]),
                       se = c(intercept[2L], slope[2L])),
  provenance = list(
    program = "Mplus", version = "9.1.1 Demo", generated_by = generated_by,
    generated_at = generated_at,
    data = list(input("partial"), input("direct"), input("mixture")),
    source = paste("equivalence/lta-completion/mplus/{partial,direct,mixture}.out: TYPE = MIXTURE,",
                   "ESTIMATOR = ML, INFORMATION = OBSERVED, STARTS 200 50, LOGCRITERION 1e-10")))

# --- Latent GOLD ------------------------------------------------------------

latentgold_fields <- function(case) {
  lines <- iconv(readLines(file.path(kit, "latentgold", paste0(case, ".lst")), warn = FALSE),
                 "latin1", "UTF-8")
  list(lines = lines, fields = strsplit(lines, "\t", fixed = TRUE))
}
latentgold_fit <- do.call(rbind, lapply(c("markov", "mixture", "decode", "gaussian"), function(case) {
  run <- latentgold_fields(case)
  statistic <- function(label) {
    as.numeric(run$fields[[grep(paste0("^", label), run$lines)[[1L]]]][[2L]])
  }
  data.frame(case = case, log_likelihood = statistic("Log-likelihood \\(LL\\)"),
             n_parameters = statistic("Number of parameters \\(Npar\\)"))
}))
mixture <- latentgold_fields("mixture")
cluster <- do.call(rbind, lapply(c("1", "x"), function(term) {
  f <- mixture$fields[[grep(sprintf("^Cluster\\(2\\)\t<-\t%s\t", term), mixture$lines)[[1L]]]]
  data.frame(term = if (term == "1") "(Intercept)" else term,
             estimate = as.numeric(f[[6L]]), se = as.numeric(f[[7L]]))
}))
gaussian <- latentgold_fields("gaussian")
coefficient <- function(run, pattern) {
  f <- run$fields[[grep(pattern, run$lines)[[1L]]]]
  as.numeric(f[6:7])
}
gaussian_table <- do.call(rbind, lapply(1:2, function(k) {
  intercept <- coefficient(gaussian, sprintf("^y\t<-\t1\t\\|\tState\\(%d\\)\t", k))
  effect <- coefficient(gaussian, sprintf("^y\t<-\tz\t\\|\tState\\(%d\\)\t", k))
  data.frame(state = k, intercept = intercept[1L], estimate = effect[1L], se = effect[2L])
}))
decode <- latentgold_fields("decode")
decode_means <- do.call(rbind, lapply(1:2, function(k) {
  data.frame(state = k,
             y1 = coefficient(decode, sprintf("^y1\t<-\t1\t\\|\tState\\(%d\\)\t", k))[1L])
}))
latentgold <- list(
  fit = latentgold_fit, cluster = cluster, gaussian = gaussian_table,
  decode_means = decode_means,
  provenance = list(
    program = "Latent GOLD", version = "6.1", generated_by = generated_by,
    generated_at = generated_at,
    data = list(input("mixture"), input("decode"), input("gaussian")),
    source = paste("equivalence/lta-completion/latentgold/*.lst: Latent GOLD 6.1 syntax,",
                   "dynamic nominal latent variables, 100 start sets, tolerance 1e-12;",
                   "perfect measurement as `state <- (b~err) 1 | Chain; b = -100`")))

forward <- utils::read.delim(file.path(kit, "latentgold", "decode-forward.txt"))
forward_table <- data.frame(id = forward$id, state_1 = forward$fState.1,
                            state_2 = forward$fState.2)
forward_path <- file.path(fixture_dir, "lta-completion-latentgold-forward.csv")
utils::write.csv(forward_table, forward_path, row.names = FALSE)
jsonlite::write_json(list(
  program = "Latent GOLD", version = "6.1", generated_by = generated_by,
  generated_at = generated_at, data = input("decode"),
  source = paste("equivalence/lta-completion/latentgold/decode-forward.txt: outfile",
                 "classification=forward of decode.lgs, the probability of each State",
                 "given the observations up to and including the row's occasion")),
  paste0(forward_path, ".provenance.json"), auto_unbox = TRUE, pretty = TRUE)

jsonlite::write_json(mplus, file.path(fixture_dir, "lta-completion-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
jsonlite::write_json(latentgold, file.path(fixture_dir, "lta-completion-latentgold.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
