# Writes fixtures/lasso-dif-mplus.json and fixtures/lasso-dif-latentgold.json,
# the stored references of the unpenalised end of test-lasso-dif.R.
#
# lca(penalty = "lasso") maximises l(theta) / n - lambda * sum |b_jp| over the
# latent class model with covariates on class membership and a direct effect
# b_jp of every covariate on every binary indicator, equal across classes.
# Neither Mplus nor Latent GOLD has an L1 penalty on maximum likelihood, so
# neither fits the screen. Both fit its end at lambda = 0: the model with
# every direct effect, by maximum likelihood. That is what is stored here.
#
# Three datasets, drawn here in base R from the model's definition and written
# to tests/equivalence/data/lasso-dif-<name>.dat (tab-delimited, a header;
# covariates rounded to four decimals):
#
#   l1  n = 600, 2 classes, u1-u5, covariates z and w; one direct effect,
#       u5 on z (1.0); the design of equivalence/lasso-dif, drawn anew
#   l2  n = 800, 2 classes, u1-u6, covariates z and the 0/1 group g; direct
#       effects u6 on g (0.9) and u2 on z (-0.8)
#   l3  n = 1000, 3 classes, u1-u6, covariate z; one direct effect, u1 on z (1.0)
#
# Mplus 9.1.1: TYPE = MIXTURE, ML, `c ON` the covariates and every item `ON`
#   every covariate in %OVERALL% (equal across classes), STARTS = 200 50.
# Latent GOLD 6.1: Cluster <- 1 + covariates; item <- 1 | Cluster + covariates.
# Stored as printed: log likelihood, free parameters, and the direct effects.
#
# Inputs and outputs are kept in equivalence/lasso-dif/parity.
#
# Run from the package root, with equivalence/ restored:
#   Rscript tests/equivalence/fixtures/make-lasso-dif.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
source(file.path("tests", "equivalence", "fixtures", "parity-programs.R"))
kit <- file.path("equivalence", "lasso-dif", "parity")
dir.create(kit, showWarnings = FALSE, recursive = TRUE)

# `membership`: (1 + covariates) x classes logit coefficients, first column 0;
# `yes`: items x classes P(u = 1) at covariates of zero; `effects`: items x
# covariates direct effects on the log odds.
draw <- function(seed, n, covariates, membership, yes, effects) {
  set.seed(seed)
  x <- covariates(n)
  linear <- cbind(1, as.matrix(x)) %*% membership
  prior <- exp(linear) / rowSums(exp(linear))
  class <- 1L + rowSums(stats::runif(n) > t(apply(prior, 1L, cumsum))[, -ncol(prior), drop = FALSE])
  items <- lapply(seq_len(nrow(yes)), function(j) {
    stats::rbinom(n, 1L, stats::plogis(stats::qlogis(yes[j, class]) +
                                         drop(as.matrix(x) %*% effects[j, ])))
  })
  cbind(x, stats::setNames(as.data.frame(items), paste0("u", seq_along(items))))
}

designs <- list(
  l1 = list(seed = 1214, n = 600L,
            covariates = function(n) data.frame(z = round(stats::rnorm(n), 4),
                                                w = round(stats::rnorm(n), 4)),
            membership = cbind(0, c(0, 0.5, 0)),
            yes = cbind(c(.2, .2, .8, .2, .2), c(.8, .8, .2, .8, .8)),
            effects = rbind(c(0, 0), c(0, 0), c(0, 0), c(0, 0), c(1, 0))),
  l2 = list(seed = 1215, n = 800L,
            covariates = function(n) data.frame(z = round(stats::rnorm(n), 4),
                                                g = stats::rbinom(n, 1L, 0.5)),
            membership = cbind(0, c(-0.2, 0.6, 0.5)),
            yes = cbind(c(.15, .2, .25, .8, .2, .3), c(.85, .8, .75, .25, .8, .7)),
            effects = rbind(c(0, 0), c(-0.8, 0), c(0, 0), c(0, 0), c(0, 0), c(0, 0.9))),
  l3 = list(seed = 1216, n = 1000L,
            covariates = function(n) data.frame(z = round(stats::rnorm(n), 4)),
            membership = cbind(0, c(0.3, 0.7), c(-0.2, -0.5)),
            yes = cbind(rep(.15, 6), c(.85, .85, .85, .15, .15, .15), rep(.85, 6)),
            effects = rbind(1, 0, 0, 0, 0, 0)))

data_path <- function(name) {
  file.path("tests", "equivalence", "data", sprintf("lasso-dif-%s.dat", name))
}
data <- lapply(designs, function(design) do.call(draw, design))
invisible(lapply(names(designs), function(name) {
  utils::write.table(data[[name]], data_path(name), sep = "\t", quote = FALSE,
                     row.names = FALSE)
  utils::write.table(data[[name]], file.path(kit, paste0(name, ".dat")), quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
}))
columns <- function(name) {
  all <- names(data[[name]])
  list(items = grep("^u[0-9]+$", all, value = TRUE),
       covariates = grep("^u[0-9]+$", all, value = TRUE, invert = TRUE))
}
n_classes <- function(name) ncol(designs[[name]]$yes)

# ---- Mplus ------------------------------------------------------------------

mplus_input <- function(name) {
  parts <- columns(name)
  on <- paste(parts$covariates, collapse = " ")
  c(sprintf("TITLE: lasso DIF at lambda = 0, %s: every direct effect, ML", name),
    sprintf("DATA: FILE IS %s.dat;", name),
    sprintf("VARIABLE: NAMES ARE %s;", paste(names(data[[name]]), collapse = " ")),
    sprintf("  CATEGORICAL = %s;", paste(parts$items, collapse = " ")),
    sprintf("  CLASSES = c (%d);", n_classes(name)),
    "ANALYSIS: TYPE = MIXTURE;",
    "  ESTIMATOR = ML;",
    "  STARTS = 200 50;",
    "  PROCESSORS = 1;",
    "  MCONVERGENCE = 0.0000001;",
    "  LOGCRITERION = 0.00000001;",
    "MODEL:",
    "  %OVERALL%",
    sprintf("  c ON %s;", on),
    sprintf("  %s ON %s;", parts$items, on),
    "OUTPUT: TECH1;")
}

# The rows "U1 ON / Z est se ..." of the first class: the effects are equal
# across classes.
mplus_effects <- function(lines, name) {
  parts <- columns(name)
  from <- grep("^MODEL RESULTS", lines)[[1L]]
  to <- grep("^Latent Class 2", lines)
  block <- lines[seq.int(from, min(to[to > from]) - 1L)]
  header <- grep("^ [A-Z0-9]+ +ON *$", block)
  rows <- grep("^    [A-Z0-9]+ +-?[0-9.]+ +[0-9.]+ ", block)
  rows <- rows[rows > header[[1L]]]
  indicator <- tolower(sub("^ ([A-Z0-9]+) +ON *$", "\\1", block[header]))[findInterval(rows, header)]
  kept <- indicator %in% parts$items & findInterval(rows, header) > 0L
  # Rows after the last ON block (thresholds) carry `$`: left out.
  kept <- kept & !grepl("[$#]", block[rows])
  result <- data.frame(
    indicator = indicator[kept],
    covariate = tolower(sub("^ +([A-Z0-9]+) .*$", "\\1", block[rows][kept])),
    estimate = vapply(block[rows][kept], function(row) printed_numbers(row)[[1L]], numeric(1L),
                      USE.NAMES = FALSE))
  result <- result[result$covariate %in% parts$covariates, ]
  stopifnot("one row per item and covariate" =
              nrow(result) == length(parts$items) * length(parts$covariates))
  result
}

mplus <- lapply(names(designs), function(name) {
  writeLines(mplus_input(name), file.path(kit, paste0(name, ".inp")))
  lines <- run_mplus(kit, name)
  stopifnot("the best log likelihood was replicated" =
              !any(grepl("BEST LOGLIKELIHOOD VALUE WAS NOT REPLICATED", lines)))
  list(version = mplus_version(lines), fit = cbind(data.frame(data = name), mplus_fit(lines)),
       effects = cbind(data.frame(data = name), mplus_effects(lines, name)))
})
versions <- unique(vapply(mplus, `[[`, character(1L), "version"))
stopifnot("one Mplus version" = length(versions) == 1L)
bind <- function(results, part) do.call(rbind, lapply(results, `[[`, part))
write_fixture(list(
  fit = bind(mplus, "fit"), effects = bind(mplus, "effects"),
  provenance = list(
    program = "Mplus", version = versions,
    generated_by = "tests/equivalence/fixtures/make-lasso-dif.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(data_path(names(designs))),
    source = paste(
      "Mplus", versions, "run by the generator: TYPE = MIXTURE, ESTIMATOR = ML, c ON the",
      "covariates and every item ON every covariate in %OVERALL%, STARTS = 200 50,",
      "PROCESSORS = 1; inputs and outputs in equivalence/lasso-dif/parity/<data>"))),
  "lasso-dif-mplus.json")

# ---- Latent GOLD ------------------------------------------------------------

latentgold_input <- function(name) {
  parts <- columns(name)
  on <- paste(parts$covariates, collapse = " + ")
  c("//LG6.1//", "version = 6.1", sprintf("infile '%s.txt'", name), "", "model",
    sprintf("title '%s';", name),
    "options",
    "   maxthreads=1;",
    "   algorithm",
    "      tolerance=1e-010 emtolerance=1e-010 emiterations=5000 nriterations=500;",
    "   startvalues",
    "      seed=1 sets=100 tolerance=1e-005 iterations=250;",
    "   bayes",
    "      categorical=0 variances=0 latent=0 poisson=0;",
    "   missing includeall;",
    "   output",
    "      parameters=first standarderrors;",
    "variables",
    sprintf("   dependent %s;", paste(sprintf("%s nominal", parts$items), collapse = ", ")),
    sprintf("   independent %s;", paste(parts$covariates, collapse = ", ")),
    sprintf("   latent Cluster nominal %d;", n_classes(name)),
    "equations",
    sprintf("   Cluster <- 1 + %s;", on),
    sprintf("   %s <- 1 | Cluster + %s;", parts$items, on),
    "end model")
}

# The rows "u1(1) <- z estimate ...": the effect on the second category
# (0/1 items: the category 1), dummy coded against the first.
latentgold_effects <- function(lines, name) {
  parts <- columns(name)
  wanted <- expand.grid(covariate = parts$covariates, indicator = parts$items,
                        stringsAsFactors = FALSE)
  wanted$estimate <- vapply(seq_len(nrow(wanted)), function(index) {
    hit <- grep(sprintf("^%s\\(1\\)\t<-\t%s\t", wanted$indicator[[index]],
                        wanted$covariate[[index]]), lines, value = TRUE)
    stopifnot("the listing has the effect" = length(hit) >= 1L)
    fields <- strsplit(hit[[1L]], "\t", fixed = TRUE)[[1L]]
    # item(1), <-, covariate, then empty cells before the estimate.
    as.numeric(fields[nzchar(fields)][[4L]])
  }, numeric(1L))
  stopifnot("every effect was read" = !anyNA(wanted$estimate))
  wanted[c("indicator", "covariate", "estimate")]
}

latentgold <- lapply(names(designs), function(name) {
  writeLines(latentgold_input(name), file.path(kit, paste0(name, ".lgs")))
  text <- file.path(kit, paste0(name, ".txt"))
  stopifnot(file.copy(data_path(name), text, overwrite = TRUE))
  lines <- run_latentgold(kit, name, text)
  list(fit = cbind(data.frame(data = name), latentgold_fit(lines)),
       effects = cbind(data.frame(data = name), latentgold_effects(lines, name)))
})
write_fixture(list(
  fit = bind(latentgold, "fit"), effects = bind(latentgold, "effects"),
  provenance = list(
    program = "Latent GOLD", version = "6.1",
    generated_by = "tests/equivalence/fixtures/make-lasso-dif.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = data_record(data_path(names(designs))),
    source = paste(
      "Latent GOLD 6.1 Syntax module under Wine, run by the generator: nominal 0/1",
      "dependents with class-specific intercepts and class-independent covariate",
      "effects, covariates on Cluster; ML (Bayes constants 0), tolerance 1e-10, 100",
      "start sets; syntax and listings in equivalence/lasso-dif/parity/<data>"))),
  "lasso-dif-latentgold.json")
