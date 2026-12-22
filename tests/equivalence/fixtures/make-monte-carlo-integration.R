# Writes fixtures/monte-carlo-integration.json, the stored reference of
# test-monte-carlo-integration.R (EST-06), from the kit
# equivalence/monte-carlo-integration, and copies the data of its second model
# to tests/equivalence/data/.
#
#   fit         model, run, program, draws, seed, log likelihood, free parameters
#   parameters  model, run, latents' key (table, class, term, parameter), the
#               estimate (Mplus's as printed, three decimals)
#   spread      model, draws: the standard deviation over 20 seeds (201 to
#               220) of latents' log likelihood under a Monte Carlo rule at
#               fixed parameters, with its mean error against a Gauss-Hermite
#               rule finer than the fit's (kit: error-by-draws.R,
#               error-by-draws.csv, the rows of the rule "each"), from which
#               the tolerances of the test at fixed parameters are derived
#
# Models: "ex84", Mplus User's Guide example 8.4 (an ordinal growth mixture,
# two random effects); "slopes4", a two-class Poisson growth mixture with four
# random effects (kit: make-data.R). Mplus runs (kit: mplus/*.inp, *.out, Mplus
# 9.1.1): Gauss-Hermite rules (INTEGRATION = 40 for ex84; 9, 7 and 5 for
# slopes4, whose reference is the first: Mplus's rule is not converged at 7
# points over four random effects) and INTEGRATION = MONTECARLO (2000) under
# MCSEED 1 to 5, all started at the same values with STARTS = 0.
#
# Run from the package root:
#   Rscript tests/equivalence/fixtures/make-monte-carlo-integration.R

kit <- file.path("equivalence", "monte-carlo-integration")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/monte-carlo-integration is restored" = dir.exists(kit))

runs <- rbind(
  data.frame(model = "ex84", run = c("gh40", sprintf("mc2000-s%d", 1:5)),
             draws = c(NA, rep(2000L, 5L)), seed = c(NA, 1:5), first = 2L),
  data.frame(model = "slopes4", run = c("gh9", "gh7", "gh5", sprintf("mc2000-s%d", 1:5)),
             draws = c(rep(NA, 3L), rep(2000L, 5L)), seed = c(rep(NA, 3L), 1:5), first = 2L))
# `first`: latents' class of Mplus's class 1, read from the Gauss-Hermite outputs (latents
# numbers its classes by size; Mplus's class 1 is the smaller in both: 0.497 and 0.416).
runs$file <- file.path(kit, "mplus", sprintf("%s-%s.out", runs$model, runs$run))
# A model enters with its Gauss-Hermite run; its Monte Carlo runs as far as
# they are in the kit.
complete <- vapply(unique(runs$model), \(model) file.exists(runs$file[runs$model == model][[1L]]),
                   logical(1))
models <- names(complete)[complete]
stopifnot("at least one model of the kit has its Gauss-Hermite run" = length(models) > 0L)
runs <- runs[runs$model %in% models & file.exists(runs$file), ]

# latents' key of each Mplus parameter; NULL for one latents does not report.
key_of <- function(header, name, class) {
  name <- toupper(name)
  coefficient <- function(term, owner = class) sprintf("coefficients|%s|%s", owner, term)
  growth <- c(I = "(Intercept)", S = "time")
  slopes <- c(S1 = "a", S2 = "b")
  if (header == "I.ON" && name == "X") return(coefficient("x", "common"))
  if (header == "S.ON" && name == "X") return(coefficient("time:x", "common"))
  if (header %in% c("Intercepts", "Means") && name %in% names(growth)) {
    return(coefficient(growth[[name]]))
  }
  if (header == "Means" && name %in% names(slopes)) return(coefficient(slopes[[name]], "common"))
  if (header == "Thresholds" && grepl("^U1\\$", name)) {
    step <- as.integer(sub("^U1\\$", "", name))
    return(sprintf("coefficients|common|threshold:%d|%d", step - 1L, step))
  }
  if (header %in% c("Residual.Variances", "Variances") && name %in% names(growth)) {
    return(sprintf("random|common|%s|Variance", growth[[name]]))
  }
  if (header == "Variances" && name %in% names(slopes)) {
    return(sprintf("random|common|%s|Variance", slopes[[name]]))
  }
  if (header == "S.WITH" && name == "I") return("random|common|(Intercept) ~ time|Covariance")
  if (header == "C#1.ON" && name == "X") return("membership|class_2|x")
  if (header %in% c("Intercepts", "Means") && name == "C#1") {
    return("membership|class_2|(Intercept)")
  }
  NULL
}

# Mplus's MODEL RESULTS as a table: class ("1", "2", "categorical"), header in
# MplusAutomation's form ("I.ON", "Means", "Residual.Variances"), parameter,
# estimate and standard error; and the log likelihood and free parameters.
read_output <- function(file) {
  lines <- readLines(file)
  from <- grep("^MODEL RESULTS", lines)[1L]
  to <- grep("^(QUALITY OF NUMERICAL RESULTS|LOGISTIC REGRESSION ODDS RATIO RESULTS|ODDS RATIO)",
             lines)
  body <- lines[seq(from + 1L, min(to[to > from]) - 1L)]
  state <- list(class = NA_character_, header = NA_character_, rows = list())
  # Each line needs the class and header set by the lines before it: a fold.
  state <- Reduce(function(state, line) {
    if (grepl("^Latent Class [0-9]+", line)) {
      state$class <- sub("^Latent Class ([0-9]+).*", "\\1", line)
    } else if (grepl("^Categorical Latent Variables", line)) {
      state$class <- "categorical"
    } else if (grepl("^ [A-Za-z]", line)) {
      state$header <- gsub(" +", ".", trimws(sub("\\|", "BY", line)))
    } else if (grepl("^    [A-Za-z]", line)) {
      fields <- strsplit(trimws(line), " +")[[1L]]
      state$rows[[length(state$rows) + 1L]] <- data.frame(
        LatentClass = state$class, paramHeader = state$header, param = fields[[1L]],
        est = as.numeric(fields[[2L]]), se = as.numeric(fields[[3L]]),
        est_se = as.numeric(fields[[4L]]))
    }
    state
  }, body, state)
  number_after <- function(pattern) {
    as.numeric(sub(".* ", "", trimws(lines[grep(pattern, lines)[1L]])))
  }
  stopifnot("the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  list(parameters = do.call(rbind, state$rows),
       log_likelihood = number_after("^ +H0 Value"),
       n_parameters = number_after("^Number of Free Parameters"))
}

rows <- lapply(seq_len(nrow(runs)), \(r) {
  run <- runs[r, ]
  output <- read_output(run$file)
  p <- output$parameters
  p <- p[!(p$se == 0 & p$est_se == 999), ]
  latents_class <- ifelse(p$LatentClass == "1", sprintf("class_%d", run$first),
                          ifelse(p$LatentClass == "2", sprintf("class_%d", 3L - run$first),
                                 "categorical"))
  keys <- vapply(seq_len(nrow(p)), \(i) {
    key_of(p$paramHeader[[i]], p$param[[i]], latents_class[[i]]) %||% NA_character_
  }, character(1))
  # Mplus's C#1 is against its last class: latents' class_2 against class_1
  # when Mplus's class 1 is latents' class 2; otherwise the sign turns.
  membership <- grepl("^membership", keys)
  sign <- if (run$first == 2L) 1 else -1
  kept <- data.frame(model = run$model, run = run$run, key = keys,
                     estimate = ifelse(membership, sign * p$est, p$est), se = p$se)
  kept <- kept[!is.na(kept$key), ]
  kept <- kept[!duplicated(kept$key), ]
  list(fit = data.frame(model = run$model, run = run$run, program = "Mplus",
                        draws = run$draws, seed = run$seed,
                        log_likelihood = output$log_likelihood,
                        n_parameters = output$n_parameters),
       parameters = kept)
})
fit <- do.call(rbind, lapply(rows, `[[`, "fit"))
parameters <- do.call(rbind, lapply(rows, `[[`, "parameters"))
stopifnot(
  "one row per model, run and key" = !anyDuplicated(parameters[c("model", "run", "key")]),
  "every run has the keys of its model's Gauss-Hermite run" = all(vapply(
    seq_len(nrow(runs)), \(r) {
      of <- \(run) sort(parameters$key[parameters$model == runs$model[[r]] & parameters$run == run])
      identical(of(runs$run[[r]]), of(runs$run[runs$model == runs$model[[r]]][[1L]]))
    }, logical(1))),
  "as many keys as free parameters" = all(vapply(seq_len(nrow(runs)), \(r) {
    sum(parameters$model == runs$model[[r]] & parameters$run == runs$run[[r]]) ==
      fit$n_parameters[[r]]
  }, logical(1))))

# The spread of latents' Monte Carlo log likelihood over seeds (kit).
spread <- utils::read.csv(file.path(kit, "error-by-draws.csv"))
spread <- spread[spread$model %in% models & spread$rule == "each" &
                   spread$draws %in% c(500L, 1000L, 2000L),
                 c("model", "n_random", "draws", "n_seeds", "gauss_hermite", "mean_error", "sd",
                   "rmse", "mean_reported_se")]
stopifnot("the spread of every model is in the kit" = all(models %in% spread$model))

data_files <- file.path("tests", "equivalence", "data", "growth-integrated-ex8.4.dat")
if ("slopes4" %in% models) {
  target <- file.path("tests", "equivalence", "data", "monte-carlo-integration-slopes4.csv")
  stopifnot(file.copy(file.path(kit, "slopes4-long.csv"), target, overwrite = TRUE))
  data_files <- c(data_files, target)
}
content <- list(
  models = models, fit = fit, parameters = parameters, spread = spread,
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-monte-carlo-integration.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(data_files, \(file) list(path = file, sha256 = unname(tools::sha256sum(file)))),
    source = paste("Mplus 9.1.1 runs of the kit equivalence/monte-carlo-integration/mplus:",
                   "User's Guide example 8.4 and a simulated two-class Poisson growth mixture",
                   "with four random effects, each with a Gauss-Hermite rule (INTEGRATION = 40;",
                   "9, 7 and 5) and with INTEGRATION = MONTECARLO (2000) under MCSEED 1 to 5, STARTS = 0",
                   "from the same values; estimator MLR. `spread` is latents' own",
                   "(error-by-draws.R of the kit).")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "monte-carlo-integration.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
