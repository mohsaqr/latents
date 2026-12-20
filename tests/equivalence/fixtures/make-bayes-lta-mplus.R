# Writes fixtures/bayes-lta-mplus.json, the Mplus reference of
# test-bayes-lta.R, and the five datasets it is fitted to
# (tests/equivalence/data/bayes-lta-<case>.csv, one row per unit and
# occasion). The data are drawn here in base R, the Mplus inputs are written
# and run here, and the draws of SAVEDATA BPARAMETERS are summarised.
#
# Mplus's Bayes estimator takes one categorical latent variable ("Analysis
# with more than one categorical latent variables is not allowed with
# ESTIMATOR=BAYES", 9.1.1), so a latent transition model of two occasions and
# K profiles is run as a mixture of K^2 classes, class (i - 1) K + j being
# profile i at the first occasion and j at the second, with the measurement
# parameters of the two occasions tied by labels. A Dirichlet(a) prior on the
# K^2 class proportions is then exactly Dirichlet(K a) on the initial
# probabilities and Dirichlet(a) on each row of the transition matrix (the
# aggregation property), which is what `class_prior = K a` and
# `transition_prior = a` of lta(estimator = "bayes") state.
#
#   bin2    300 units, 4 binary items, 2 profiles; D(1): class_prior 2,
#           transition_prior 1
#   bin3    600 units, 5 binary items, 3 profiles (9 classes); D(1):
#           class_prior 3, transition_prior 1
#   normal  400 units, 3 normal indicators, 2 profiles with their own
#           variances; D(1); means N(0, 100), variances IG(1, 1)
#   equal   300 units, 2 normal indicators, 2 profiles sharing the variances;
#           D(2): class_prior 4, transition_prior 2; N(0, 100), IG(1, 2)
#   mixed   400 units, 2 binary and 2 normal indicators, 2 profiles, 10% of
#           the values missing; D(1); N(0, 100), IG(1, 1)
#
# Response probabilities: Mplus's Bayes estimator has a probit link, so a
# N(0, 1) prior on a threshold is a uniform prior on the probability,
# `item_prior = 1`.
#
#   posterior  case, parameter (initial, transition, response_probability,
#              mean, variance), class, to, indicator, category (the data
#              value), and for each of the posterior mean, median, 2.5% and
#              97.5% quantiles the value and its Monte Carlo standard error
#              by batch means (the standard deviation of the statistic over
#              40 batches of 500 successive draws, 20 from each chain, over
#              sqrt(40)); sd, the posterior standard deviation.
#
# Run from the package root, Mplus at /Applications/Mplus/mplus:
#   Rscript tests/equivalence/fixtures/make-bayes-lta-mplus.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"))
mplus <- "/Applications/Mplus/mplus"
stopifnot("Mplus is installed" = file.exists(mplus))
data_dir <- file.path("tests", "equivalence", "data")
work <- Sys.getenv("BAYES_LTA_WORK", file.path(tempdir(), "bayes-lta-mplus"))
dir.create(work, showWarnings = FALSE, recursive = TRUE)
n_iterations <- 20000L

# ---- data ---------------------------------------------------------------------

# Two occasions of a Markov chain of profiles, one row per unit and occasion.
draw_case <- function(seed, n, initial, transition, probabilities = NULL, means = NULL,
                      sds = NULL, missing_share = 0) {
  set.seed(seed)
  n_states <- length(initial)
  first <- sample(n_states, n, replace = TRUE, prob = initial)
  second <- vapply(first, \(state) sample(n_states, 1L, prob = transition[state, ]), integer(1))
  state <- c(first, second)
  rows <- length(state)
  binary <- if (!is.null(probabilities)) {
    items <- (matrix(stats::runif(rows * ncol(probabilities)), rows) < probabilities[state, ]) + 0L
    stats::setNames(as.data.frame(items), sprintf("u%d", seq_len(ncol(items))))
  }
  normal <- if (!is.null(means)) {
    values <- means[state, ] + matrix(stats::rnorm(rows * ncol(means)), rows) * sds[state, ]
    stats::setNames(as.data.frame(round(values, 6L)), sprintf("y%d", seq_len(ncol(values))))
  }
  items <- do.call(cbind, Filter(Negate(is.null), list(binary, normal)))
  if (missing_share > 0) {
    hidden <- matrix(stats::runif(rows * ncol(items)) < missing_share, rows)
    items[hidden] <- NA
  }
  cbind(data.frame(id = rep(seq_len(n), times = 2L), time = rep(1:2, each = n)), items)
}

designs <- list(
  bin2 = list(seed = 4301L, n = 300L, initial = c(0.6, 0.4),
              transition = rbind(c(0.8, 0.2), c(0.3, 0.7)),
              probabilities = rbind(c(0.85, 0.8, 0.9, 0.8), c(0.15, 0.2, 0.1, 0.25)),
              dirichlet = 1),
  bin3 = list(seed = 4302L, n = 600L, initial = c(0.45, 0.3, 0.25),
              transition = rbind(c(0.7, 0.2, 0.1), c(0.15, 0.7, 0.15), c(0.1, 0.2, 0.7)),
              probabilities = rbind(c(0.9, 0.9, 0.85, 0.9, 0.85), c(0.9, 0.85, 0.15, 0.1, 0.15),
                                    c(0.1, 0.15, 0.1, 0.15, 0.1)),
              dirichlet = 1),
  normal = list(seed = 4303L, n = 400L, initial = c(0.55, 0.45),
                transition = rbind(c(0.75, 0.25), c(0.2, 0.8)),
                means = rbind(c(0, 1, 0), c(3, -2, 2.5)), sds = rbind(c(1, 0.8, 1), c(1.5, 1, 1)),
                dirichlet = 1, mean_prior = c(0, 100), variance_prior = c(1, 1), variances = "varying"),
  equal = list(seed = 4304L, n = 300L, initial = c(0.5, 0.5),
               transition = rbind(c(0.7, 0.3), c(0.25, 0.75)),
               means = rbind(c(0, 0), c(2.5, 2)), sds = rbind(c(1, 1.2), c(1, 1.2)),
               dirichlet = 2, mean_prior = c(0, 100), variance_prior = c(1, 2), variances = "equal"),
  mixed = list(seed = 4305L, n = 400L, initial = c(0.6, 0.4),
               transition = rbind(c(0.8, 0.2), c(0.3, 0.7)),
               probabilities = rbind(c(0.85, 0.8), c(0.2, 0.15)),
               means = rbind(c(0, 1), c(2.5, -1.5)), sds = rbind(c(1, 0.8), c(1.3, 1)),
               missing_share = 0.1, dirichlet = 1, mean_prior = c(0, 100), variance_prior = c(1, 1),
               variances = "varying"))
datasets <- lapply(designs, \(design) {
  draw_case(design$seed, design$n, design$initial, design$transition, design$probabilities,
            design$means, design$sds, design$missing_share %||% 0)
})
targets <- vapply(names(datasets), \(case) {
  target <- file.path(data_dir, sprintf("bayes-lta-%s.csv", case))
  utils::write.csv(datasets[[case]], target, row.names = FALSE)
  target
}, character(1))

# ---- Mplus inputs ---------------------------------------------------------------

items_of <- \(case) setdiff(names(datasets[[case]]), c("id", "time"))
wide_name <- \(item, occasion) sprintf("%st%d", item, occasion)
# One row per unit: the items of the first occasion, then those of the second.
write_wide <- function(case) {
  long <- datasets[[case]]
  items <- items_of(case)
  wide <- cbind(long[long$time == 1L, items], long[long$time == 2L, items])
  wide[is.na(wide)] <- -9
  utils::write.table(wide, file.path(work, sprintf("%s.dat", case)), row.names = FALSE,
                     col.names = FALSE)
}
make_input <- function(case) {
  design <- designs[[case]]
  items <- items_of(case)
  binary <- grepl("^u", items)
  n_states <- length(design$initial)
  n_classes <- n_states^2
  equal <- identical(design$variances, "equal")
  names_wide <- c(wide_name(items, 1L), wide_name(items, 2L))
  # The start values are the generating ones, so the chains label alike.
  start <- \(state) c(if (any(binary)) stats::qnorm(1 - design$probabilities[state, ]),
                      if (any(!binary)) design$means[state, ])
  label <- \(kind, state) sprintf("%s%d_%d", kind, state, seq_along(items))
  measurement <- \(state, occasion) {
    location <- sprintf("  [%s%s*%.3f] (%s);", wide_name(items, occasion), ifelse(binary, "$1", ""),
                        start(state), label(ifelse(binary, "p", "m"), state))
    spread <- if (any(!binary) && !equal) {
      sprintf("  %s (%s);", wide_name(items[!binary], occasion), label("v", state)[!binary])
    }
    c(location, spread)
  }
  classes <- unlist(lapply(seq_len(n_classes), \(class) {
    c(sprintf("  %%c#%d%%", class), measurement((class - 1L) %/% n_states + 1L, 1L),
      measurement((class - 1L) %% n_states + 1L, 2L))
  }))
  states <- seq_len(n_states)
  thresholds <- unlist(lapply(states, \(state) label("p", state)[binary]))
  means <- unlist(lapply(states, \(state) label("m", state)[!binary]))
  variances <- if (equal) sprintf("e%d", which(!binary)) else {
    unlist(lapply(states, \(state) label("v", state)[!binary]))
  }
  c(sprintf("TITLE: Bayes latent transition model %s as %d classes;", case, n_classes),
    sprintf("DATA: FILE = %s.dat;", case),
    strwrap(sprintf("VARIABLE: NAMES = %s;", paste(names_wide, collapse = " ")), 80, exdent = 4),
    "  MISSING = ALL (-9);",
    if (any(binary)) {
      strwrap(sprintf("  CATEGORICAL = %s;", paste(names_wide[rep(binary, 2L)], collapse = " ")),
              80, exdent = 4)
    },
    sprintf("  CLASSES = c (%d);", n_classes),
    "ANALYSIS: TYPE = MIXTURE;", "  ESTIMATOR = BAYES;", "  PROCESSORS = 1;", "  CHAINS = 2;",
    sprintf("  BSEED = %d;", design$seed), sprintf("  FBITERATIONS = %d;", n_iterations), "MODEL:",
    "  %OVERALL%", sprintf("  [c#%d] (d%d);", seq_len(n_classes - 1L), seq_len(n_classes - 1L)),
    if (equal) {
      sprintf("  %s (e%d);", c(wide_name(items[!binary], 1L), wide_name(items[!binary], 2L)),
              rep(which(!binary), 2L))
    },
    classes, "MODEL PRIORS:",
    sprintf("  d%d ~ D(%s,%s);", seq_len(n_classes - 1L), design$dirichlet, design$dirichlet),
    if (length(thresholds) > 0L) sprintf("  %s ~ N(0,1);", thresholds),
    if (length(means) > 0L) {
      sprintf("  %s ~ N(%s,%s);", means, design$mean_prior[[1L]], design$mean_prior[[2L]])
    },
    if (length(means) > 0L) {
      sprintf("  %s ~ IG(%s,%s);", variances, design$variance_prior[[1L]], design$variance_prior[[2L]])
    },
    "OUTPUT: TECH1 TECH8;", sprintf("SAVEDATA: BPARAMETERS = %s-draws.dat;", case))
}
inputs <- lapply(stats::setNames(nm = names(datasets)), make_input)

run <- function(case) {
  stopifnot("Mplus input lines are under 90 characters" = all(nchar(inputs[[case]]) < 90L))
  write_wide(case)
  writeLines(inputs[[case]], file.path(work, paste0(case, ".inp")))
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  unlink(paste0(case, c(".out", "-draws.dat")))
  status <- system2(mplus, paste0(case, ".inp"), stdout = FALSE)
  stopifnot("Mplus ran" = status == 0L)
  lines <- readLines(paste0(case, ".out"))
  stopifnot("the run ended normally" = any(grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", lines)))
  list(lines = lines, draws = as.matrix(utils::read.table(paste0(case, "-draws.dat"))))
}

# ---- reading the draws ----------------------------------------------------------

# The columns of BPARAMETERS, from the output's "Order of parameters saved".
saved_columns <- function(lines) {
  from <- grep("Order of parameters saved", lines)[[1L]]
  listed <- trimws(lines[seq(from + 1L, length(lines))])
  listed <- listed[cumsum(grepl("^Beginning Time", listed)) == 0L & nzchar(listed)]
  stopifnot("the listing starts with the chain and the iteration" =
              identical(listed[1:2], c("Chain number", "Iteration number")))
  listed <- listed[-(1:2)]
  pick <- \(pattern, group) ifelse(grepl(pattern, listed), sub(pattern, group, listed), NA_character_)
  measured <- "^Parameter [0-9]+, %C#([0-9]+)%: (\\[ )?([A-Z0-9]+)(\\$1)?( \\])? \\(equality/label\\)$"
  probability <- "^%C#([0-9]+)%: ([A-Z0-9]+), Category([0-9]+)$"
  data.frame(
    kind = ifelse(grepl(probability, listed), "probability",
                  ifelse(grepl("^Class [0-9]+ proportion$", listed), "proportion",
                         ifelse(grepl("C#[0-9]+ \\]", listed), "logit",
                                ifelse(!grepl(measured, listed), NA_character_,
                                       ifelse(grepl("\\$1", listed), "threshold",
                                              ifelse(grepl("\\[", listed), "mean", "variance")))))),
    class = as.integer(ifelse(grepl(probability, listed), pick(probability, "\\1"),
                              ifelse(grepl("^Class", listed), sub("^Class ([0-9]+) .*$", "\\1", listed),
                                     pick(measured, "\\1")))),
    variable = tolower(ifelse(grepl(probability, listed), pick(probability, "\\2"), pick(measured, "\\3"))),
    category = as.integer(pick(probability, "\\3")), stringsAsFactors = FALSE)
}
# Posterior mean, median and the two limits with their batch-means errors.
summarise <- function(values) {
  batch <- rep(seq_len(40L), each = 500L)
  stopifnot("40 batches of 500 draws" = length(batch) == length(values))
  statistics <- list(mean = mean, median = stats::median,
                     lower = \(x) stats::quantile(x, 0.025, names = FALSE),
                     upper = \(x) stats::quantile(x, 0.975, names = FALSE))
  estimate <- vapply(statistics, \(statistic) statistic(values), numeric(1))
  error <- vapply(statistics, \(statistic) {
    stats::sd(tapply(values, batch, statistic)) / sqrt(40)
  }, numeric(1))
  c(estimate, stats::setNames(error, paste0(names(error), "_mcse")), sd = stats::sd(values))
}
read_case <- function(case) {
  output <- run(case)
  design <- designs[[case]]
  items <- items_of(case)
  n_states <- length(design$initial)
  states <- seq_len(n_states)
  columns <- saved_columns(output$lines)
  draws <- output$draws
  stopifnot("every saved column is recognised" = !anyNA(columns$kind),
            "BPARAMETERS has the chain, the iteration and the listed columns" =
              ncol(draws) == nrow(columns) + 2L,
            "two chains of the stated length" = nrow(draws) == 2L * n_iterations)
  # Mplus summarises the second half of each chain.
  values <- draws[draws[, 2L] > n_iterations / 2, -(1:2), drop = FALSE]
  # The profile a class gives to a variable: the first occasion's by the
  # class's row, the second's by its column.
  occasion <- as.integer(sub("^.*t([12])$", "\\1", columns$variable))
  item <- sub("t[12]$", "", columns$variable)
  state <- ifelse(occasion == 1L, (columns$class - 1L) %/% n_states + 1L,
                  (columns$class - 1L) %% n_states + 1L)
  first <- \(kind, one_state, one_item, category = NA_integer_) {
    hit <- which(columns$kind == kind & state == one_state & item == one_item &
                   (is.na(category) | columns$category == category))
    stopifnot("the parameter is among the saved columns" = length(hit) >= 1L)
    hit[[1L]]
  }
  joint <- values[, columns$kind == "proportion", drop = FALSE]
  stopifnot("one proportion per joint class" = ncol(joint) == n_states^2)
  row <- \(parameter, class, to, indicator, category, draws_of) {
    cbind(data.frame(case = case, parameter = parameter, class = class, to = to, indicator = indicator,
                     category = category, stringsAsFactors = FALSE), t(summarise(draws_of)))
  }
  initial_draws <- vapply(states, \(i) rowSums(joint[, (i - 1L) * n_states + states, drop = FALSE]),
                          numeric(nrow(joint)))
  binary <- items[grepl("^u", items)]
  normal <- setdiff(items, binary)
  equal <- identical(design$variances, "equal")
  rows <- c(
    lapply(states, \(i) row("initial", i, NA_integer_, NA_character_, NA_character_, initial_draws[, i])),
    unlist(lapply(states, \(i) lapply(states, \(j) {
      row("transition", i, j, NA_character_, NA_character_,
          joint[, (i - 1L) * n_states + j] / initial_draws[, i])
    })), recursive = FALSE),
    # Mplus's first category is the data value 0.
    unlist(lapply(states, \(i) unlist(lapply(binary, \(one) lapply(1:2, \(category) {
      row("response_probability", i, NA_integer_, one, as.character(category - 1L),
          values[, first("probability", i, one, category)])
    })), recursive = FALSE)), recursive = FALSE),
    unlist(lapply(states, \(i) lapply(normal, \(one) {
      row("mean", i, NA_integer_, one, NA_character_, values[, first("mean", i, one)])
    })), recursive = FALSE),
    if (equal) {
      lapply(normal, \(one) row("variance", NA_integer_, NA_integer_, one, NA_character_,
                                values[, first("variance", 1L, one)]))
    } else {
      unlist(lapply(states, \(i) lapply(normal, \(one) {
        row("variance", i, NA_integer_, one, NA_character_, values[, first("variance", i, one)])
      })), recursive = FALSE)
    })
  psr <- grep("^ +[0-9]+ +[0-9]+\\.[0-9]+ +[0-9]+ *$", output$lines, value = TRUE)
  list(posterior = do.call(rbind, rows),
       final_psr = as.numeric(strsplit(trimws(psr[[length(psr)]]), " +")[[1L]][[2L]]),
       version = sub("^Mplus VERSION ([0-9.]+).*$", "\\1",
                     grep("^Mplus VERSION", output$lines, value = TRUE)[[1L]]))
}
results <- lapply(stats::setNames(nm = names(datasets)), read_case)
version <- unique(vapply(results, `[[`, character(1), "version"))
stopifnot("one Mplus version" = length(version) == 1L)
posterior <- do.call(rbind, lapply(results, `[[`, "posterior"))
rownames(posterior) <- NULL

prior_of <- \(design, name) if (is.null(design[[name]])) NA_character_ else {
  paste(design[[name]], collapse = ", ")
}
content <- list(
  posterior = posterior,
  cases = data.frame(
    case = names(datasets), data = basename(targets),
    units = vapply(designs, `[[`, integer(1), "n"),
    n_profiles = vapply(designs, \(design) length(design$initial), integer(1)),
    class_prior = vapply(designs, \(design) design$dirichlet * length(design$initial), numeric(1)),
    transition_prior = vapply(designs, `[[`, numeric(1), "dirichlet"),
    mean_prior = vapply(designs, prior_of, character(1), "mean_prior"),
    variance_prior = vapply(designs, prior_of, character(1), "variance_prior"),
    variance_model = vapply(designs, \(design) design$variances %||% NA_character_, character(1)),
    final_psr = vapply(results, `[[`, numeric(1), "final_psr")),
  inputs = lapply(inputs, paste, collapse = "\n"),
  provenance = list(
    program = "Mplus", version = version,
    generated_by = "tests/equivalence/fixtures/make-bayes-lta-mplus.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(target) {
      list(path = target, sha256 = unname(tools::sha256sum(target)))
    }),
    source = paste("Mplus", version, "(full), TYPE = MIXTURE, ESTIMATOR = BAYES, CHAINS = 2,",
                   "FBITERATIONS = 20000; a two-occasion latent transition model run as K^2 classes",
                   "with tied measurement; initial and transition probabilities computed from the",
                   "saved class proportions; summaries and batch-means Monte Carlo errors computed by",
                   "the generating script from the second half of each chain of SAVEDATA",
                   "BPARAMETERS; inputs in `inputs`")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "bayes-lta-mplus.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
