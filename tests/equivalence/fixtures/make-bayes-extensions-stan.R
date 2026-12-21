# Writes fixtures/bayes-extensions-stan.json, the Stan reference of
# test-bayes-lta-occasion.R and test-bayes-two-level.R, and the datasets it is
# fitted to (tests/equivalence/data/bayes-ext-<case>.csv). The data are drawn
# here in base R; Stan samples the posterior with every class summed out of
# the likelihood (NUTS), so nothing of its algorithm is shared with the Gibbs
# samplers of the package.
#
# Models (equivalence/bayes-extensions/stan/, copied into the fixture):
#   lta-occasion.stan  latent transition model of T occasions, one transition
#                      matrix per step, by the forward recursion
#   two-level.stan     nonparametric two-level latent class / profile model:
#                      per group, the sum over its group class of the product
#                      over its rows of the mixture over the classes
# Priors, as in the package: Dirichlet(1) on every probability vector, means
# N(0, 100), variances inverse gamma(1, 1) (stated in `cases`).
#
#   lta-poly      300 units, 3 occasions, 2 profiles, three items of three
#                 categories and one normal indicator, a matrix per step
#   lta-k3        500 units, 4 occasions, 3 profiles, five binary items, a
#                 matrix per step
#   two-lca       80 groups of 12 rows, 2 group classes, 3 classes, five
#                 binary items
#   two-lca-poly  90 groups of 20 rows, 3 group classes, 2 classes, four items
#                 of three categories
#   two-lpa       60 groups of 15 rows, 2 group classes, 2 classes, three
#                 normal indicators with class variances
#   two-mixed     70 groups of 12 rows, 2 group classes, 2 classes, two binary
#                 items and two normal indicators
#
# Sampling: 4 chains of 1000 warm-up and 2500 kept iterations, adapt_delta
# 0.95, every chain started at the generating values (so that the chains
# explore the labelling of the generating model); every kept draw is then
# relabelled to the generating values, the classes by the measurement and the
# group classes by their class sizes, by enumerating the permutations here.
#
#   posterior  case, parameter, group_class, class, to, occasion, indicator,
#              category; mean, median, lower, upper (2.5% and 97.5%), their
#              Monte Carlo standard errors by batch means (40 batches of 250
#              successive draws, 10 from each chain), sd.
#
# Run from the package root (about 25 minutes, one core):
#   Rscript tests/equivalence/fixtures/make-bayes-extensions-stan.R [case ...]
# With case names only those are sampled; the others are kept from the
# fixture already written.

stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "rstan is installed" = requireNamespace("rstan", quietly = TRUE))
data_dir <- file.path("tests", "equivalence", "data")
kit <- file.path("equivalence", "bayes-extensions")
target <- file.path("tests", "equivalence", "fixtures", "bayes-extensions-stan.json")
requested <- commandArgs(trailingOnly = TRUE)
warmup <- 1000L
kept <- 2500L
n_chains <- 4L

# ---- designs --------------------------------------------------------------------

# Response probabilities: one profiles-by-categories matrix per item.
binary <- \(first) lapply(seq_len(ncol(first)), \(item) cbind(1 - first[, item], first[, item]))
designs <- list(
  `lta-poly` = list(
    model = "lta", seed = 5101L, n = 300L, initial = c(0.6, 0.4),
    transition = list(rbind(c(0.85, 0.15), c(0.25, 0.75)), rbind(c(0.6, 0.4), c(0.45, 0.55))),
    probabilities = list(rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6)), rbind(c(0.6, 0.3, 0.1), c(0.15, 0.25, 0.6)),
                         rbind(c(0.65, 0.25, 0.1), c(0.1, 0.2, 0.7))),
    means = rbind(0, 2), sds = rbind(1, 1.3)),
  `lta-k3` = list(
    model = "lta", seed = 5102L, n = 500L, initial = c(0.45, 0.3, 0.25),
    transition = list(rbind(c(0.8, 0.15, 0.05), c(0.1, 0.8, 0.1), c(0.05, 0.15, 0.8)),
                      rbind(c(0.6, 0.3, 0.1), c(0.2, 0.6, 0.2), c(0.1, 0.3, 0.6)),
                      rbind(c(0.7, 0.1, 0.2), c(0.3, 0.6, 0.1), c(0.05, 0.25, 0.7))),
    probabilities = binary(rbind(c(0.9, 0.9, 0.85, 0.9, 0.85), c(0.9, 0.85, 0.15, 0.1, 0.15),
                                 c(0.1, 0.15, 0.1, 0.15, 0.1)))),
  `two-lca` = list(
    model = "two_level", seed = 5103L, groups = 80L, size = 12L, group_sizes = c(0.55, 0.45),
    sizes = rbind(c(0.6, 0.3, 0.1), c(0.1, 0.3, 0.6)),
    probabilities = binary(rbind(c(0.9, 0.9, 0.85, 0.9, 0.85), c(0.9, 0.85, 0.15, 0.1, 0.15),
                                 c(0.1, 0.15, 0.1, 0.15, 0.1)))),
  `two-lca-poly` = list(
    model = "two_level", seed = 5104L, groups = 90L, size = 20L, group_sizes = c(0.4, 0.3, 0.3),
    sizes = rbind(c(0.9, 0.1), c(0.5, 0.5), c(0.1, 0.9)),
    probabilities = list(rbind(c(0.75, 0.15, 0.1), c(0.1, 0.2, 0.7)), rbind(c(0.7, 0.2, 0.1), c(0.1, 0.25, 0.65)),
                         rbind(c(0.7, 0.2, 0.1), c(0.05, 0.25, 0.7)), rbind(c(0.8, 0.1, 0.1), c(0.1, 0.2, 0.7)))),
  `two-lpa` = list(
    model = "two_level", seed = 5105L, groups = 60L, size = 15L, group_sizes = c(0.5, 0.5),
    sizes = rbind(c(0.8, 0.2), c(0.25, 0.75)),
    means = rbind(c(0, 1, 0), c(2.5, -1, 2)), sds = rbind(c(1, 0.8, 1), c(1.4, 1, 1.2))),
  `two-mixed` = list(
    model = "two_level", seed = 5106L, groups = 70L, size = 12L, group_sizes = c(0.6, 0.4),
    sizes = rbind(c(0.75, 0.25), c(0.2, 0.8)),
    probabilities = binary(rbind(c(0.85, 0.8), c(0.2, 0.15))),
    means = rbind(c(0, 1), c(2.5, -1.5)), sds = rbind(c(1, 0.8), c(1.3, 1))))
stopifnot("the requested cases are designs" = all(requested %in% names(designs)))

# The indicators of the rows whose classes are `state`.
draw_items <- function(design, state) {
  rows <- length(state)
  categorical <- if (!is.null(design$probabilities)) {
    values <- vapply(design$probabilities, \(item) {
      cumulative <- t(apply(item[state, , drop = FALSE], 1L, cumsum))
      rowSums(stats::runif(rows) > cumulative[, -ncol(cumulative), drop = FALSE])
    }, numeric(rows))
    stats::setNames(as.data.frame(values + 0L), sprintf("u%d", seq_along(design$probabilities)))
  }
  normal <- if (!is.null(design$means)) {
    values <- design$means[state, , drop = FALSE] +
      matrix(stats::rnorm(rows * ncol(design$means)), rows) * design$sds[state, , drop = FALSE]
    stats::setNames(as.data.frame(round(values, 6L)), sprintf("y%d", seq_len(ncol(values))))
  }
  do.call(cbind, Filter(Negate(is.null), list(categorical, normal)))
}
draw_case <- function(design) {
  set.seed(design$seed)
  if (identical(design$model, "lta")) {
    occasions <- length(design$transition) + 1L
    states <- Reduce(\(before, step) {
      cumulative <- t(apply(step[before, , drop = FALSE], 1L, cumsum))
      1L + rowSums(stats::runif(design$n) > cumulative[, -ncol(cumulative), drop = FALSE])
    }, design$transition, accumulate = TRUE,
    sample(length(design$initial), design$n, replace = TRUE, prob = design$initial))
    state <- unlist(states)
    return(cbind(data.frame(id = rep(seq_len(design$n), times = occasions),
                            time = rep(seq_len(occasions), each = design$n)), draw_items(design, state)))
  }
  group_class <- sample(length(design$group_sizes), design$groups, replace = TRUE, prob = design$group_sizes)
  group <- rep(seq_len(design$groups), each = design$size)
  cumulative <- t(apply(design$sizes[group_class[group], , drop = FALSE], 1L, cumsum))
  state <- 1L + rowSums(stats::runif(length(group)) > cumulative[, -ncol(cumulative), drop = FALSE])
  cbind(data.frame(group = group), draw_items(design, state))
}
datasets <- lapply(designs, draw_case)
targets <- vapply(names(datasets), \(case) {
  path <- file.path(data_dir, sprintf("bayes-ext-%s.csv", case))
  utils::write.csv(datasets[[case]], path, row.names = FALSE)
  path
}, character(1))

# ---- Stan -----------------------------------------------------------------------

priors <- list(a_init = 1, a_row = 1, a_group = 1, a_class = 1, a_item = 1, m0 = 0, v0 = 100, ig_shape = 1,
               ig_scale = 1)
dimensions <- function(design) {
  list(K = if (identical(design$model, "lta")) length(design$initial) else ncol(design$sizes),
       C = length(design$probabilities), L = if (is.null(design$probabilities)) 2L else ncol(design$probabilities[[1L]]),
       Q = if (is.null(design$means)) 0L else ncol(design$means))
}
stan_data <- function(case) {
  design <- designs[[case]]
  data <- datasets[[case]]
  size <- dimensions(design)
  categorical <- as.matrix(data[grep("^u", names(data))]) + 1L
  normal <- as.matrix(data[grep("^y", names(data))])
  if (identical(design$model, "lta")) {
    occasions <- length(design$transition) + 1L
    # The rows are ordered by occasion and, within it, by unit.
    c(list(N = design$n, T = occasions, u = array(categorical, c(design$n, occasions, size$C)),
           y = array(normal, c(design$n, occasions, size$Q)), by_step = 1L),
      size, priors[c("a_init", "a_row", "a_item", "m0", "v0", "ig_shape", "ig_scale")])
  } else {
    c(list(N = nrow(data), G = design$groups, H = length(design$group_sizes), group = data$group,
           u = array(categorical, c(nrow(data), size$C)), y = array(normal, c(nrow(data), size$Q))),
      size, priors[c("a_group", "a_class", "a_item", "m0", "v0", "ig_shape", "ig_scale")])
  }
}
# The generating values in Stan's parameters: the start of every chain.
stan_start <- function(case) {
  design <- designs[[case]]
  size <- dimensions(design)
  measurement <- list(
    prob = if (size$C == 0L) array(0, c(size$K, 0L, size$L)) else {
      array(unlist(lapply(seq_len(size$L), \(category) {
        vapply(design$probabilities, \(item) item[, category], numeric(size$K))
      })), c(size$K, size$C, size$L))
    },
    mu = if (size$Q > 0L) design$means else array(0, c(size$K, 0L)),
    s2 = if (size$Q > 0L) design$sds^2 else array(0, c(size$K, 0L)))
  if (identical(design$model, "lta")) {
    steps <- length(design$transition)
    c(list(initial = design$initial,
           trans = aperm(array(unlist(design$transition), c(size$K, size$K, steps)), c(3L, 1L, 2L))), measurement)
  } else c(list(omega = design$group_sizes, pi = design$sizes), measurement)
}
# The positions of a parameter's indices that number the classes and the
# group classes.
class_positions <- list(initial = 1L, trans = 2:3, prob = 1L, mu = 1L, s2 = 1L, pi = 2L)
group_positions <- list(omega = 1L, pi = 1L)
permutations <- function(n) {
  if (n == 1L) return(matrix(1L, 1L, 1L))
  do.call(rbind, lapply(seq_len(n), \(first) {
    rest <- permutations(n - 1L)
    cbind(first, matrix(seq_len(n)[-first][rest], nrow(rest)))
  }))
}
# For a permutation (new label k is sampled label order[k]): the column each
# column takes its value from.
source_columns <- function(columns, positions, order) {
  family <- sub("\\[.*$", "", columns)
  indices <- strsplit(sub("^[a-z0-9]+\\[(.*)\\]$", "\\1", columns), ",")
  renamed <- vapply(seq_along(columns), \(column) {
    index <- as.integer(indices[[column]])
    at <- positions[[family[column]]]
    if (!is.null(at)) index[at] <- order[index[at]]
    sprintf("%s[%s]", family[column], paste(index, collapse = ","))
  }, character(1))
  match(renamed, columns)
}
# Every draw in the labelling nearest the pivot's on the signature columns.
relabel <- function(draws, positions, n_labels, signature, pivot, scale) {
  orders <- permutations(n_labels)
  sources <- lapply(seq_len(nrow(orders)), \(row) source_columns(colnames(draws), positions, orders[row, ]))
  cost <- vapply(sources, \(source) {
    moved <- draws[, source[signature], drop = FALSE]
    rowSums(sweep(sweep(moved, 2L, pivot, "-"), 2L, scale, "/")^2)
  }, numeric(nrow(draws)))
  best <- max.col(-cost, ties.method = "first")
  relabelled <- draws
  invisible(lapply(seq_along(sources), \(choice) {
    rows <- best == choice
    relabelled[rows, ] <<- draws[rows, sources[[choice]], drop = FALSE]
  }))
  list(draws = relabelled, moved = mean(best != 1L))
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
# The table's labels of one Stan parameter.
label_of <- function(column) {
  family <- sub("\\[.*$", "", column)
  index <- as.integer(strsplit(sub("^[a-z0-9]+\\[(.*)\\]$", "\\1", column), ",")[[1L]])
  row <- \(parameter, group_class = NA_integer_, class = NA_integer_, to = NA_integer_, occasion = NA_integer_,
           indicator = NA_character_, category = NA_character_) {
    data.frame(parameter = parameter, group_class = group_class, class = class, to = to, occasion = occasion,
               indicator = indicator, category = category, stringsAsFactors = FALSE)
  }
  switch(family,
    initial = row("initial", class = index[1L]),
    trans = row("transition", class = index[2L], to = index[3L], occasion = index[1L] + 1L),
    omega = row("group_class_size", group_class = index[1L]),
    pi = row("class_size", group_class = index[1L], class = index[2L]),
    # Category l of Stan is the data value l - 1.
    prob = row("response_probability", class = index[1L], indicator = sprintf("u%d", index[2L]),
               category = as.character(index[3L] - 1L)),
    mu = row("mean", class = index[1L], indicator = sprintf("y%d", index[2L])),
    s2 = row("variance", class = index[1L], indicator = sprintf("y%d", index[2L])),
    stop("a Stan parameter this script does not read: ", column))
}
models <- list(lta = file.path(kit, "stan", "lta-occasion.stan"),
               two_level = file.path(kit, "stan", "two-level.stan"))
compiled <- new.env()
sample_case <- function(case) {
  design <- designs[[case]]
  if (is.null(compiled[[design$model]])) {
    compiled[[design$model]] <- rstan::stan_model(models[[design$model]])
  }
  start <- stan_start(case)
  fit <- rstan::sampling(compiled[[design$model]], data = stan_data(case), chains = n_chains,
                         iter = warmup + kept, warmup = warmup, seed = design$seed, cores = 1L, refresh = 0L,
                         init = rep(list(start), n_chains), control = list(adapt_delta = 0.95))
  saveRDS(fit, file.path(kit, "stan", sprintf("%s.rds", case)))
  by_chain <- rstan::extract(fit, permuted = FALSE)
  draws <- do.call(rbind, lapply(seq_len(dim(by_chain)[[2L]]), \(chain) by_chain[, chain, ]))
  draws <- draws[, colnames(draws) != "lp__", drop = FALSE]
  pivot <- unlist(lapply(names(start), \(name) {
    value <- start[[name]]
    index <- as.matrix(do.call(expand.grid, lapply(dim(value) %||% length(value), seq_len)))
    stats::setNames(as.vector(value), sprintf("%s[%s]", name, apply(index, 1L, paste, collapse = ",")))
  }))
  stopifnot("the start names every sampled parameter" = setequal(names(pivot), colnames(draws)))
  pivot <- pivot[colnames(draws)]
  measured <- grep("^(prob|mu)\\[", colnames(draws))
  spread <- ifelse(grepl("^mu", colnames(draws)[measured]),
                   stats::sd(unlist(datasets[[case]][grep("^y", names(datasets[[case]]))])), 1)
  classes <- relabel(draws, class_positions, dimensions(design)$K, measured, pivot[measured], spread)
  moved <- c(classes = classes$moved, groups = 0)
  draws <- classes$draws
  if (identical(design$model, "two_level")) {
    sizes <- grep("^pi\\[", colnames(draws))
    groups <- relabel(draws, group_positions, length(design$group_sizes), sizes, pivot[sizes], 1)
    draws <- groups$draws
    moved[["groups"]] <- groups$moved
  }
  summary_of <- rstan::summary(fit)$summary
  sampler <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  posterior <- do.call(rbind, lapply(colnames(draws), \(column) {
    cbind(data.frame(case = case, stringsAsFactors = FALSE), label_of(column), t(summarise(draws[, column])))
  }))
  list(posterior = posterior,
       diagnostics = data.frame(
         case = case, divergent = sum(vapply(sampler, \(chain) sum(chain[, "divergent__"]), numeric(1))),
         largest_rhat = max(summary_of[rownames(summary_of) != "lp__", "Rhat"]),
         smallest_ess = min(summary_of[rownames(summary_of) != "lp__", "n_eff"]),
         relabelled_classes = moved[["classes"]], relabelled_groups = moved[["groups"]],
         ran_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), stringsAsFactors = FALSE))
}

previous <- if (file.exists(target) && length(requested) > 0L) jsonlite::read_json(target, simplifyVector = TRUE)
run <- if (length(requested) > 0L) requested else names(designs)
results <- lapply(stats::setNames(nm = run), sample_case)
posterior <- rbind(
  if (!is.null(previous)) previous$posterior[!previous$posterior$case %in% run, ],
  do.call(rbind, lapply(results, `[[`, "posterior")))
diagnostics <- rbind(
  if (!is.null(previous)) previous$diagnostics[!previous$diagnostics$case %in% run, ],
  do.call(rbind, lapply(results, `[[`, "diagnostics")))
posterior <- posterior[order(match(posterior$case, names(designs))), ]
diagnostics <- diagnostics[order(match(diagnostics$case, names(designs))), ]
rownames(posterior) <- NULL
rownames(diagnostics) <- NULL
stopifnot("every case is in the fixture" = setequal(diagnostics$case, names(designs)),
          "no divergent transition" = all(diagnostics$divergent == 0L))

cases <- data.frame(
  case = names(designs), model = vapply(designs, `[[`, character(1), "model"), data = basename(targets),
  n_profiles = vapply(designs, \(design) dimensions(design)$K, integer(1)),
  n_group_classes = vapply(designs, \(design) length(design$group_sizes), integer(1)),
  class_prior = 1, transition_prior = 1, group_prior = 1, item_prior = 1, mean_prior = "0, 100",
  variance_prior = "1, 1",
  draws = sprintf("%d chains of %d kept draws", n_chains, kept), stringsAsFactors = FALSE)
rownames(cases) <- NULL
content <- list(
  posterior = posterior, cases = cases, diagnostics = diagnostics,
  models = lapply(models, \(path) paste(readLines(path), collapse = "\n")),
  provenance = list(
    program = "Stan", version = as.character(utils::packageVersion("rstan")),
    generated_by = "tests/equivalence/fixtures/make-bayes-extensions-stan.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("rstan", as.character(utils::packageVersion("rstan")), "(Stan", rstan::stan_version(),
                   "), NUTS on the likelihood with the classes summed out (models in `models`);",
                   n_chains, "chains of", warmup, "warm-up and", kept, "kept iterations, adapt_delta 0.95,",
                   "every chain started at the generating values, every draw relabelled to them;",
                   "summaries and batch-means Monte Carlo errors computed by the generating script")))
jsonlite::write_json(content, target, auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
