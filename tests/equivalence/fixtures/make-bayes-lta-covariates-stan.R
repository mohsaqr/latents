# Writes fixtures/bayes-lta-covariates-stan.json, the Stan reference of
# test-bayes-lta-covariates.R, and the two datasets it is fitted to
# (tests/equivalence/data/bayes-ext-<case>.csv, one row per unit and
# occasion). The data are drawn here in base R; Stan samples the posterior
# with the profiles summed out of the likelihood (NUTS), so nothing of its
# algorithm is shared with the sampler of the package.
#
# Model (equivalence/bayes-extensions/stan/lta-covariates.stan, copied into
# the fixture): the initial logits against the last profile linear in `x`,
# read at the first occasion; the logits of a move against staying linear in
# `z`, read at the occasion moved into. Priors, as in the package with
# `coefficient_prior = 5`: every coefficient of a move N(0, 5); the initial
# coefficients the differences from the last profile of independent N(0, 2.5)
# coefficients, one set per profile; Dirichlet(1) on the response
# probabilities.
#
#   cov-k2  400 units, 3 occasions, 2 profiles, four binary items
#   cov-k3  600 units, 3 occasions, 3 profiles, five binary items
#
# Sampling: 4 chains of 1000 warm-up and 2500 kept iterations, adapt_delta
# 0.95, every chain started at the generating values. The script stops if a
# kept draw is nearer another labelling of the profiles than the generating
# one, so the draws are summarised as sampled.
#
#   posterior  case, parameter (initial_coefficient: of profile `class`
#              against profile `to`, for every ordered pair of profiles, so
#              that a fit with its profiles in another order finds its own
#              reference profile; transition_coefficient: of the move from
#              `class` to `to` against staying; initial and transition: the
#              probabilities averaged over the units and over the moves;
#              response_probability), group_class, class, to, occasion,
#              indicator, category; mean, median, lower, upper, their Monte
#              Carlo standard errors by batch means (40 batches of 250
#              successive draws, 10 from each chain), sd.
#
# Run from the package root (one core):
#   Rscript tests/equivalence/fixtures/make-bayes-lta-covariates-stan.R

stopifnot("run from the package root" = file.exists("DESCRIPTION"),
          "rstan is installed" = requireNamespace("rstan", quietly = TRUE))
data_dir <- file.path("tests", "equivalence", "data")
kit <- file.path("equivalence", "bayes-extensions")
model_file <- file.path(kit, "stan", "lta-covariates.stan")
warmup <- 1000L
kept <- 2500L
n_chains <- 4L
prior_variance <- 5

# `initial`: intercept and slope of every profile but the last, against the
# last. `moves`: for every origin, intercepts and slopes of the moves to the
# other profiles in their order, against staying.
binary <- \(first) lapply(seq_len(ncol(first)), \(item) cbind(1 - first[, item], first[, item]))
designs <- list(
  `cov-k2` = list(seed = 5201L, n = 400L, occasions = 3L,
                  initial = rbind(0.4, 0.8),
                  moves = list(rbind(-1.4, 0.7), rbind(-1.0, -0.6)),
                  probabilities = binary(rbind(c(0.85, 0.8, 0.9, 0.75), c(0.15, 0.25, 0.1, 0.2)))),
  `cov-k3` = list(seed = 5202L, n = 600L, occasions = 3L,
                  initial = rbind(c(0.5, 0.2), c(0.8, -0.6)),
                  moves = list(rbind(c(-1.4, -2), c(0.7, 0.3)), rbind(c(-1.6, -1.4), c(-0.5, 0.6)),
                               rbind(c(-2, -1.2), c(0.4, -0.7))),
                  probabilities = binary(rbind(c(0.9, 0.9, 0.85, 0.9, 0.85), c(0.9, 0.85, 0.15, 0.1, 0.15),
                                               c(0.1, 0.15, 0.1, 0.15, 0.1)))))
softmax_draw <- function(predictor) {
  weights <- exp(predictor)
  cumulative <- t(apply(weights / rowSums(weights), 1L, cumsum))
  1L + rowSums(stats::runif(nrow(predictor)) > cumulative[, -ncol(cumulative), drop = FALSE])
}
draw_case <- function(design) {
  set.seed(design$seed)
  n_states <- ncol(design$initial) + 1L
  x <- round(stats::rnorm(design$n), 6L)
  z <- matrix(round(stats::rnorm(design$n * design$occasions), 6L), design$n)
  states <- matrix(NA_integer_, design$n, design$occasions)
  states[, 1L] <- softmax_draw(cbind(cbind(1, x) %*% design$initial, 0))
  # A `for` loop over occasions: each state is drawn given the one before.
  for (occasion in seq_len(design$occasions)[-1L]) {
    predictor <- t(vapply(seq_len(design$n), \(unit) {
      from <- states[unit, occasion - 1L]
      value <- numeric(n_states)
      value[-from] <- c(1, z[unit, occasion]) %*% design$moves[[from]]
      value
    }, numeric(n_states)))
    states[, occasion] <- softmax_draw(predictor)
  }
  state <- as.vector(states)
  items <- vapply(design$probabilities, \(item) as.integer(stats::runif(length(state)) < item[state, 2L]),
                  integer(length(state)))
  cbind(data.frame(id = rep(seq_len(design$n), times = design$occasions),
                   time = rep(seq_len(design$occasions), each = design$n),
                   x = rep(x, times = design$occasions), z = as.vector(z)),
        stats::setNames(as.data.frame(items), sprintf("u%d", seq_along(design$probabilities))))
}
datasets <- lapply(designs, draw_case)
targets <- vapply(names(datasets), \(case) {
  path <- file.path(data_dir, sprintf("bayes-ext-%s.csv", case))
  utils::write.csv(datasets[[case]], path, row.names = FALSE)
  path
}, character(1))

# ---- Stan -----------------------------------------------------------------------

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
permutations <- function(n) {
  if (n == 1L) return(matrix(1L, 1L, 1L))
  do.call(rbind, lapply(seq_len(n), \(first) {
    rest <- permutations(n - 1L)
    cbind(first, matrix(seq_len(n)[-first][rest], nrow(rest)))
  }))
}
covariate_names <- c("(Intercept)", "x")
move_names <- c("(Intercept)", "z")
label_of <- function(column, n_states) {
  family <- sub("\\[.*$", "", column)
  index <- as.integer(strsplit(sub("^[a-z_]+\\[(.*)\\]$", "\\1", column), ",")[[1L]])
  row <- \(parameter, class = NA_integer_, to = NA_integer_, indicator = NA_character_, category = NA_character_) {
    data.frame(parameter = parameter, group_class = NA_integer_, class = class, to = to, occasion = NA_integer_,
               indicator = indicator, category = category, stringsAsFactors = FALSE)
  }
  switch(family,
    contrast = row("initial_coefficient", class = index[1L], to = index[2L], indicator = covariate_names[index[3L]]),
    g = row("transition_coefficient", class = index[1L], to = seq_len(n_states)[-index[1L]][index[3L]],
            indicator = move_names[index[2L]]),
    initial_mean = row("initial", class = index[1L]),
    move_mean = row("transition", class = index[1L], to = index[2L]),
    prob = row("response_probability", class = index[1L], indicator = sprintf("u%d", index[2L]),
               category = as.character(index[3L] - 1L)),
    stop("a Stan parameter this script does not read: ", column))
}
compiled <- rstan::stan_model(model_file)
sample_case <- function(case) {
  design <- designs[[case]]
  data <- datasets[[case]]
  n_states <- ncol(design$initial) + 1L
  n_items <- length(design$probabilities)
  first <- data[data$time == 1L, ]
  stan_data <- list(
    N = design$n, T = design$occasions, K = n_states, C = n_items, L = 2L, P1 = 2L, P2 = 2L,
    # The rows are ordered by occasion and, within it, by unit.
    u = array(as.matrix(data[sprintf("u%d", seq_len(n_items))]) + 1L, c(design$n, design$occasions, n_items)),
    x = cbind(1, first$x),
    z = aperm(array(cbind(1, data$z), c(design$n, design$occasions, 2L)), c(2L, 1L, 3L)),
    a_item = 1, s = prior_variance)
  start <- list(
    a = cbind(design$initial, 0), g = aperm(array(unlist(design$moves), c(2L, n_states - 1L, n_states)), c(3L, 1L, 2L)),
    prob = array(unlist(lapply(1:2, \(category) {
      vapply(design$probabilities, \(item) item[, category], numeric(n_states))
    })), c(n_states, n_items, 2L)))
  fit <- rstan::sampling(compiled, data = stan_data, chains = n_chains, iter = warmup + kept, warmup = warmup,
                         seed = design$seed, cores = 1L, refresh = 0L, init = rep(list(start), n_chains),
                         control = list(adapt_delta = 0.95),
                         pars = c("contrast", "g", "initial_mean", "move_mean", "prob"))
  saveRDS(fit, file.path(kit, "stan", sprintf("%s.rds", case)))
  by_chain <- rstan::extract(fit, permuted = FALSE)
  draws <- do.call(rbind, lapply(seq_len(dim(by_chain)[[2L]]), \(chain) by_chain[, chain, ]))
  draws <- draws[, colnames(draws) != "lp__", drop = FALSE]
  # No draw is nearer another labelling: the squared distance of the response
  # probabilities from the generating ones is smallest for the labels as
  # sampled.
  truth <- vapply(design$probabilities, \(item) item[, 2L], numeric(n_states))
  sampled <- \(draw) matrix(draws[draw, sprintf("prob[%d,%d,2]", rep(seq_len(n_states), times = n_items),
                                                 rep(seq_len(n_items), each = n_states))], n_states)
  orders <- permutations(n_states)
  nearest <- vapply(seq_len(nrow(draws)), \(draw) {
    which.min(apply(orders, 1L, \(order) sum((sampled(draw)[order, ] - truth)^2)))
  }, integer(1))
  stopifnot("every draw is in the generating labelling" = all(nearest == 1L))
  contrast_self <- grepl("^contrast\\[([0-9]+),\\1,", colnames(draws))
  read <- colnames(draws)[!contrast_self]
  summary_of <- rstan::summary(fit)$summary
  summary_of <- summary_of[rownames(summary_of) %in% read, ]
  sampler <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  list(posterior = do.call(rbind, lapply(read, \(column) {
         cbind(data.frame(case = case, stringsAsFactors = FALSE), label_of(column, n_states),
               t(summarise(draws[, column])))
       })),
       diagnostics = data.frame(
         case = case, divergent = sum(vapply(sampler, \(chain) sum(chain[, "divergent__"]), numeric(1))),
         largest_rhat = max(summary_of[, "Rhat"]), smallest_ess = min(summary_of[, "n_eff"]),
         ran_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), stringsAsFactors = FALSE))
}
results <- lapply(stats::setNames(nm = names(designs)), sample_case)
posterior <- do.call(rbind, lapply(results, `[[`, "posterior"))
diagnostics <- do.call(rbind, lapply(results, `[[`, "diagnostics"))
rownames(posterior) <- NULL
rownames(diagnostics) <- NULL
stopifnot("no divergent transition" = all(diagnostics$divergent == 0L))
cases <- data.frame(
  case = names(designs), data = basename(targets),
  n_profiles = vapply(designs, \(design) ncol(design$initial) + 1L, integer(1)),
  item_prior = 1, coefficient_prior = prior_variance,
  draws = sprintf("%d chains of %d kept draws", n_chains, kept), stringsAsFactors = FALSE)
rownames(cases) <- NULL
content <- list(
  posterior = posterior, cases = cases, diagnostics = diagnostics,
  model = paste(readLines(model_file), collapse = "\n"),
  provenance = list(
    program = "Stan", version = as.character(utils::packageVersion("rstan")),
    generated_by = "tests/equivalence/fixtures/make-bayes-lta-covariates-stan.R",
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    data = lapply(unname(targets), \(path) list(path = path, sha256 = unname(tools::sha256sum(path)))),
    source = paste("rstan", as.character(utils::packageVersion("rstan")), "(Stan", rstan::stan_version(),
                   "), NUTS on the likelihood of a latent transition model with covariates of the initial",
                   "and transition logits, the profiles summed out (model in `model`);", n_chains, "chains of",
                   warmup, "warm-up and", kept, "kept iterations, adapt_delta 0.95, every chain started at",
                   "the generating values; summaries and batch-means Monte Carlo errors computed by the",
                   "generating script")))
jsonlite::write_json(content, file.path("tests", "equivalence", "fixtures", "bayes-lta-covariates-stan.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
