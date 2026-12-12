# Writes fixtures/growth-integrated-mplus.json, the stored reference of
# test-growth-integrated.R, from Mplus runs of User's Guide examples 8.3 to 8.5
# (growth mixtures of a censored, an ordinal and a count outcome, ALGORITHM =
# INTEGRATION), and copies their data to tests/equivalence/data/.
#
#   fit         run, example, log likelihood, free parameters, BIC, as printed
#   parameters  run, example, latents' key (table, class, term, parameter),
#               Mplus's estimate and standard error as printed
#
# The runs, in the kit equivalence/growth-integrated/mplus/ (inputs beside them):
#   ex8.3, ex8.4         the posted inputs run by the Mplus 9.1.1 Demo
#   ex8.3fine, ex8.4fine the same at the posted runs' best seed (OPTSEED) with 40
#                        integration points and tight convergence criteria
#   ex8.5zip             the posted output of part 1 of example 8.5 (Mplus 9.1.1);
#                        eight count outcomes, over the Demo's limit of six
#   ex8.5zip6            part 1 on its first six occasions, run by the Demo
#   ex8.5nb              the posted output of part 2 (negative binomial)
# Mplus numbers its classes from 1; latents orders them by size. The pairing
# below was read from the class-specific intercepts of each output.
#
# Run from the package root: Rscript tests/equivalence/fixtures/make-growth-integrated-mplus.R

kit <- file.path("equivalence", "growth-integrated", "mplus")
stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "the kit equivalence/growth-integrated is restored" = dir.exists(kit))

runs <- data.frame(
  run = c("ex8.3", "ex8.3fine", "ex8.4", "ex8.4fine", "ex8.5zip", "ex8.5zip6", "ex8.5nb"),
  example = c("ex8.3", "ex8.3", "ex8.4", "ex8.4", "ex8.5zip", "ex8.5zip", "ex8.5nb"),
  file = c("ex8.3.out", "ex8.3fine.out", "ex8.4.out", "ex8.4fine.out",
           "posted/ex8.5part1.out", "ex8.5zip6.out", "posted/ex8.5part2.out"),
  # latents' class of Mplus class 1 (the other is Mplus class 2)
  first = c(2L, 2L, 2L, 2L, 2L, 1L, 1L))
runs <- runs[file.exists(file.path(kit, runs$file)), ]

read_output <- function(file) {
  MplusAutomation::readModels(file.path(kit, file), what = c("summaries", "parameters"),
                              quiet = TRUE)
}

# latents' key of each Mplus parameter: a function of Mplus's header, name and
# class (as latents' class); NULL for a parameter latents does not report
# (fixed loadings and the repeated copies of an equal parameter).
key_of <- function(example, header, name, class) {
  name <- toupper(name)
  coefficient <- function(term, owner = class) {
    sprintf("coefficients|%s|%s", owner, term)
  }
  growth <- c(I = "(Intercept)", S = "time", Q = "I(time^2)")
  if (header == "I.ON" && name == "X") return(coefficient("x", "common"))
  if (header == "S.ON" && name == "X") return(coefficient("time:x", "common"))
  if (header %in% c("Intercepts", "Means") && name %in% names(growth)) {
    # Example 8.4's class 2 intercept mean is fixed at 0 (latents' reference).
    return(coefficient(growth[[name]]))
  }
  if (header == "Thresholds" && grepl("^U1\\$", name)) {
    step <- as.integer(sub("^U1\\$", "", name))
    return(sprintf("coefficients|common|threshold:%d|%d", step - 1L, step))
  }
  if (header == "Intercepts" && name == "U1#1") return(coefficient("inflation:(Intercept)", "common"))
  if (header == "Means" && name == "SI") return(coefficient("inflation:time", "common"))
  if (header == "Means" && name == "QI") return(coefficient("inflation:I(time^2)", "common"))
  if (header == "Residual.Variances" && name %in% c("I", "S")) {
    return(sprintf("random|common|%s|Variance", growth[[name]]))
  }
  if (header == "S.WITH" && name == "I") return("random|common|(Intercept) ~ time|Covariance")
  if (header == "Residual.Variances" && grepl("^Y[0-9]$", name)) {
    return(sprintf("occasion|common|%d|variance", as.integer(sub("^Y", "", name)) - 1L))
  }
  if (header == "Dispersion" && grepl("^U[0-9]$", name)) {
    return(sprintf("occasion|common|%s|dispersion",
                   format((as.integer(sub("^U", "", name)) - 1L) / 10)))
  }
  if (header == "C#1.ON" && name == "X") return("membership|class_2|x")
  if (header == "Intercepts" && name == "C#1") return("membership|class_2|(Intercept)")
  NULL
}

rows <- lapply(seq_len(nrow(runs)), \(r) {
  run <- runs[r, ]
  output <- read_output(run$file)
  p <- output$parameters$unstandardized
  # Parameters Mplus holds fixed (S.E. 0, Est./S.E. 999) are not estimates.
  p <- p[!(p$se == 0 & p$est_se == 999), ]
  latents_class <- ifelse(p$LatentClass == "1", sprintf("class_%d", run$first),
                          ifelse(p$LatentClass == "2", sprintf("class_%d", 3L - run$first),
                                 "categorical"))
  keys <- vapply(seq_len(nrow(p)), \(i) {
    key_of(run$example, p$paramHeader[[i]], p$param[[i]], latents_class[[i]]) %||% NA_character_
  }, character(1))
  # Mplus labels C#1 against its last class: latents' class_2 against class_1
  # when Mplus's class 1 is latents' class 2; otherwise the sign turns.
  membership <- grepl("^membership", keys)
  sign <- if (run$first == 2L) 1 else -1
  kept <- data.frame(run = run$run, example = run$example, key = keys,
                     estimate = ifelse(membership, sign * p$est, p$est),
                     se = p$se)
  kept <- kept[!is.na(kept$key), ]
  kept <- kept[!duplicated(kept$key), ]
  summaries <- output$summaries
  list(fit = data.frame(run = run$run, example = run$example, log_likelihood = summaries$LL,
                        n_parameters = summaries$Parameters, bic = summaries$BIC),
       parameters = kept)
})
fit <- do.call(rbind, lapply(rows, `[[`, "fit"))
parameters <- do.call(rbind, lapply(rows, `[[`, "parameters"))
stopifnot("one row per run and key" = !anyDuplicated(parameters[c("run", "key")]))

data_files <- c("ex8.3.dat", "ex8.4.dat", "ex8.5a.dat", "ex8.5b.dat")
targets <- file.path("tests", "equivalence", "data", paste0("growth-integrated-", data_files))
stopifnot(all(file.copy(file.path(kit, data_files), targets, overwrite = TRUE)))
content <- list(
  fit = fit, parameters = parameters,
  provenance = list(
    program = "Mplus", version = "9.1.1",
    generated_by = "tests/equivalence/fixtures/make-growth-integrated-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(targets, \(target) list(path = target,
                                          sha256 = unname(tools::sha256sum(target)))),
    source = paste("Mplus User's Guide examples 8.3, 8.4 and 8.5 (posted inputs, data and",
                   "outputs); the Mplus 9.1.1 Demo runs of the kit",
                   "equivalence/growth-integrated/mplus (ex8.3, ex8.4, their refined",
                   "OPTSEED runs with INTEGRATION = 40, and ex8.5zip6); estimator MLR")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures",
                                        "growth-integrated-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
