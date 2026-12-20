# The edition of DESCRIPTION (Config/testthat/edition: 3), stated here because a re-run
# of this file outside the package finds no DESCRIPTION and would fall back to edition 2.
testthat::local_edition(3)

# simulate() of three model families that test-simulate-power.R (profiles and
# classes) does not reach: known classes (lpa()/lca() with known_class), group
# classes with random group intercepts (multilpa(family = "additive")) and the
# random-intercept latent transition model (lta(random_intercept = TRUE)).
# Each fitted model is a population: its parameters are read from its tables
# and what a large draw shows is set against
#   closed forms       the shares, means, variances, covariances and response
#                      probabilities the parameters imply, written here from
#                      each model's definition (for the random intercept, the
#                      integral over the standard normal by stats::integrate())
#   mclust             mclust::simVVI() draws of the Gaussian mixture of each
#                      known class
#   base R generator   additive_draw() of helper-additive-data.R, an
#                      independent generator of the group-class model
# A draw agrees with a closed form within Monte Carlo error only. Every
# comparison declares four standard errors of the compared statistic as its
# tolerance (of the difference, for two independent samples), from the closed
# form's own variance.

closed_form <- "independent: moments implied by the fitted model's parameters, base R"
se_share <- function(p, n) sqrt(max(p * (1 - p)) / min(n))

# ---- known classes -------------------------------------------------------------
# Two known classes, two profiles whose shares differ between the known
# classes; two continuous and three binary indicators (the design of
# test-known-class-likelihood.R).
known_data <- withr::with_seed(601L, {
  n <- 600L
  g <- sample(c("a", "b"), n, replace = TRUE, prob = c(0.45, 0.55))
  profile <- 1L + stats::rbinom(n, 1L, ifelse(g == "a", 0.3, 0.7))
  data.frame(g = g,
             y1 = stats::rnorm(n, c(0, 3)[profile] + c(0, 0.5)[(g == "b") + 1L], c(1, 1.2)[profile]),
             y2 = stats::rnorm(n, c(0, -2)[profile], c(0.9, 0.7)[profile]),
             u1 = stats::rbinom(n, 1L, c(0.2, 0.8)[profile]),
             u2 = stats::rbinom(n, 1L, c(0.1, 0.7)[profile]),
             u3 = stats::rbinom(n, 1L, c(0.3, 0.9)[profile]))
})
known_covers <- "simulate.multilpa_known_class()"
n_known <- 200000L

test_that("a model with known classes draws each known class's own Gaussian mixture", {
  fit <- lpa(known_data, c("y1", "y2"), n_profiles = 2, known_class = "g", invariance = "none",
             n_starts = 6, seed = 1, tol = 1e-12)
  shares <- as.data.frame(get_results(fit, "profile_probabilities"))
  profiles <- as.data.frame(get_results(fit, "profiles"))
  drawn <- simulate(fit, n = n_known, seed = 21)
  cells <- unique(profiles[c("known_class", "profile")])
  key <- sprintf("known class %s, profile %d", cells$known_class, cells$profile)
  in_cell <- \(i) drawn$g == cells$known_class[[i]] & drawn$true_class == cells$profile[[i]]
  cell_n <- vapply(seq_len(nrow(cells)), \(i) sum(in_cell(i)), numeric(1))
  known_n <- vapply(as.character(cells$known_class), \(known) sum(drawn$g == known), numeric(1))
  # The known classes are observed: the draw keeps the design's.
  expect_reference(as.vector(table(drawn$g)) / n_known,
                   as.vector(table(known_data$g)) / nrow(known_data),
                   reference = closed_form, covers = known_covers, tolerance = 1 / nrow(known_data),
                   quantity = "shares of the known classes in 200000 draws",
                   note = "the design's rows are drawn at random, none more than once more often than another")
  expected_share <- shares$probability[match(paste(cells$known_class, cells$profile),
                                             paste(shares$known_class, shares$profile))]
  expect_reference(unname(cell_n / known_n), expected_share, reference = closed_form,
                   covers = known_covers, key = key,
                   tolerance = 4 * se_share(expected_share, known_n),
                   quantity = "share of each profile within its known class, 200000 draws")
  parameter <- function(i, indicator, column) {
    profiles[[column]][profiles$known_class == cells$known_class[[i]] &
                         profiles$profile == cells$profile[[i]] & profiles$indicator == indicator]
  }
  invisible(lapply(c("y1", "y2"), function(indicator) {
    mean_of <- vapply(seq_len(nrow(cells)), \(i) parameter(i, indicator, "mean"), numeric(1))
    variance_of <- vapply(seq_len(nrow(cells)), \(i) parameter(i, indicator, "variance"), numeric(1))
    expect_reference(vapply(seq_len(nrow(cells)), \(i) mean(drawn[[indicator]][in_cell(i)]), numeric(1)),
                     mean_of, reference = closed_form, covers = known_covers, key = key,
                     tolerance = 4 * sqrt(max(variance_of) / min(cell_n)),
                     quantity = sprintf("mean of %s by known class and profile, 200000 draws", indicator))
    expect_reference(vapply(seq_len(nrow(cells)), \(i) stats::var(drawn[[indicator]][in_cell(i)]), numeric(1)),
                     variance_of, reference = closed_form, covers = known_covers, key = key,
                     tolerance = 4 * max(variance_of) * sqrt(2 / (min(cell_n) - 1)),
                     quantity = sprintf("variance of %s by known class and profile, 200000 draws", indicator))
    # Within a known class and profile the indicator is normal.
    distance <- vapply(seq_len(nrow(cells)), \(i) {
      z <- (drawn[[indicator]][in_cell(i)] - mean_of[[i]]) / sqrt(variance_of[[i]])
      unname(stats::ks.test(z, "pnorm")$statistic)
    }, numeric(1))
    expect_reference(distance, rep(0, nrow(cells)), reference = "stats", covers = known_covers,
                     key = key, tolerance = 1.95 / sqrt(min(cell_n)),
                     quantity = sprintf("Kolmogorov-Smirnov distance of %s from its normal, by known class and profile",
                                        indicator),
                     note = "stats::ks.test(); 1.95 / sqrt(n) is the 0.1% critical distance")
  }))
  # The indicators are independent within a profile.
  within <- vapply(seq_len(nrow(cells)), \(i) stats::cor(drawn$y1[in_cell(i)], drawn$y2[in_cell(i)]),
                   numeric(1))
  expect_reference(within, rep(0, nrow(cells)), reference = closed_form, covers = known_covers,
                   key = key, tolerance = 4 / sqrt(min(cell_n)),
                   quantity = "correlation of y1 and y2 within known class and profile, 200000 draws")

  skip_without_reference("mclust")
  invisible(lapply(sort(unique(known_data$g)), function(known) {
    rows <- profiles[profiles$known_class == known, ]
    # Indicators in rows, profiles in columns.
    of <- \(column) matrix(rows[[column]][order(rows$profile, rows$indicator)], 2L)
    variances <- of("variance")
    of_known <- shares[shares$known_class == known, ]
    ours <- drawn[drawn$g == known, c("y1", "y2")]
    theirs <- withr::with_seed(22, mclust::simVVI(n = nrow(ours), parameters = list(
      pro = of_known$probability[order(of_known$profile)], mean = of("mean"),
      variance = list(modelName = "VVI", d = 2L, G = 2L,
                      sigma = array(c(diag(variances[, 1L]), diag(variances[, 2L])), c(2L, 2L, 2L)),
                      scale = apply(variances, 2L, \(v) sqrt(prod(v))),
                      shape = apply(variances, 2L, \(v) v / sqrt(prod(v)))))))
    theirs <- as.data.frame(theirs)
    moments <- \(x) c(colMeans(x), vapply(x, stats::var, numeric(1)), stats::cov(x)[1L, 2L])
    spread <- max(vapply(ours, stats::var, numeric(1)))
    expect_reference(unname(moments(ours)), unname(moments(theirs[-1L])), reference = "mclust",
                     covers = known_covers,
                     key = c("mean y1", "mean y2", "variance y1", "variance y2", "covariance"),
                     tolerance = 4 * sqrt(2) * spread * sqrt(3 / nrow(ours)),
                     quantity = sprintf("marginal means, variances and covariance of y1 and y2, known class %s",
                                        known),
                     note = paste("two independent samples: four standard errors of the difference, a fourth",
                                  "moment bounded by three times the squared variance"))
    expect_reference(mean(drawn$true_class[drawn$g == known] == 1L), mean(theirs[[1L]] == 1L),
                     reference = "mclust", covers = known_covers,
                     tolerance = 4 * sqrt(2 * 0.25 / nrow(ours)),
                     quantity = sprintf("share of profile 1 in known class %s, against mclust's draw", known))
  }))
})

test_that("known classes with shared response probabilities draw their response patterns", {
  items <- c("u1", "u2", "u3")
  fit <- lca(known_data, items, n_classes = 2, known_class = "g", invariance = "measurement",
             n_starts = 6, seed = 1, tol = 1e-12)
  shares <- as.data.frame(get_results(fit, "profile_probabilities"))
  responses <- as.data.frame(get_results(fit, "responses"))
  drawn <- simulate(fit, n = n_known, seed = 23)
  patterns <- as.matrix(expand.grid(rep(list(0:1), 3L)))
  invisible(lapply(sort(unique(known_data$g)), function(known) {
    exact <- vapply(seq_len(nrow(patterns)), \(row) {
      sum(vapply(1:2, \(profile) {
        item <- vapply(seq_along(items), \(j) {
          responses$probability[responses$known_class == known & responses$profile == profile &
                                  responses$indicator == items[[j]] &
                                  as.character(responses$category) == as.character(patterns[row, j])]
        }, numeric(1))
        shares$probability[shares$known_class == known & shares$profile == profile] * prod(item)
      }, numeric(1)))
    }, numeric(1))
    of_known <- drawn[drawn$g == known, ]
    observed <- tabulate(as.vector(as.matrix(of_known[items]) %*% 2^(0:2)) + 1L, 8L) / nrow(of_known)
    expect_reference(observed, exact, reference = closed_form, covers = known_covers,
                     tolerance = 4 * se_share(exact, nrow(of_known)),
                     quantity = sprintf("proportions of the 8 response patterns in known class %s, 200000 draws",
                                        known),
                     note = "closed form: sum over profiles of the profile's share in the known class times its item probabilities")
  }))
})

# ---- group classes with random group intercepts ------------------------------------
additive_truth <- list(means = rbind(c(-1, 0.5), c(1.2, -0.7)),
                       between = rbind(c(0.3, 0.4), c(0.5, 0.2)),
                       within = c(0.8, 1.1), weights = c(0.45, 0.55))
additive_sizes <- rep(c(2L, 3L, 5L, 6L), 150L)
additive_covers <- "simulate.multilpa_additive()"

# What a sample of groups shows of the model: per variable the mean, the
# variance of one row and the covariance of the first two rows of a group.
additive_moments <- function(data, id, vars) {
  position <- stats::ave(seq_len(nrow(data)), data[[id]], FUN = seq_along)
  unlist(lapply(vars, \(name) {
    c(mean = mean(data[[name]]), variance = stats::var(data[[name]]),
      covariance = stats::cov(data[[name]][position == 1L], data[[name]][position == 2L]))
  }))
}

test_that("a group-class model draws group intercepts and rows with the fitted moments", {
  population <- additive_draw(additive_truth, additive_sizes, seed = 20260930)
  fit <- multilpa(population, c("y1", "y2"), "group", n_group_classes = 2, family = "additive",
                  n_starts = 4, seed = 1)
  table <- as.data.frame(fit)
  classes <- paste0("group_class_", 1:2)
  vars <- c("y1", "y2")
  estimate <- function(parameter, level, class, indicator) {
    table$estimate[table$parameter == parameter & table$level == level &
                     table$group_class == class & table$indicator %in% indicator]
  }
  weight <- vapply(classes, \(class) estimate("weight", "group_class", class, NA), numeric(1))
  by_class <- \(parameter) t(vapply(classes, \(class) {
    vapply(vars, \(name) estimate(parameter, "between", class, name), numeric(1))
  }, numeric(2)))
  means <- by_class("mean")
  between <- by_class("variance")
  within <- vapply(vars, \(name) estimate("variance", "within", "shared", name), numeric(1))
  n_groups <- 100000L
  drawn <- simulate(fit, n = n_groups, seed = 31)
  groups <- drawn[!duplicated(drawn$group), ]
  expect_reference(mean(groups$true_group_class == 1L), weight[[1L]], reference = closed_form,
                   covers = additive_covers, tolerance = 4 * se_share(weight[[1L]], n_groups),
                   quantity = "share of group class 1 among 100000 drawn groups")
  key <- paste(rep(vars, each = 3L), c("mean", "variance of a row", "covariance of two rows of a group"))
  invisible(lapply(1:2, function(class) {
    of_class <- drawn[drawn$true_group_class == class, ]
    n_class <- sum(groups$true_group_class == class)
    total <- between[class, ] + within
    expect_reference(unname(additive_moments(of_class, "group", vars)),
                     as.vector(rbind(means[class, ], total, between[class, ])),
                     reference = closed_form, covers = additive_covers, key = key,
                     # A mean and a variance come from n_class groups of
                     # correlated rows, the covariance from n_class pairs.
                     tolerance = 4 * sqrt(2) * max(total) / sqrt(n_class),
                     quantity = sprintf("means, variances and within-group covariances, group class %d, 100000 groups",
                                        class),
                     note = "closed form: the class mean; between + within variance; the between variance")
  }))
  # An independent generator of the same model at the fitted parameters, with
  # the group sizes of the first 20000 drawn groups.
  n_theirs <- 20000L
  sizes <- as.vector(table(drawn$group))[seq_len(n_theirs)]
  theirs <- additive_draw(list(means = unname(means), between = unname(between),
                               within = unname(within), weights = unname(weight)),
                          sizes, seed = 32)
  spread <- max(vapply(drawn[vars], stats::var, numeric(1)))
  expect_reference(unname(additive_moments(drawn, "group", vars)),
                   unname(additive_moments(theirs, "group", vars)),
                   reference = "independent: additive_draw(), a base R generator of the group-class model (helper-additive-data.R)",
                   covers = additive_covers, key = key,
                   tolerance = 4 * sqrt(3) * spread * sqrt(1 / n_groups + 1 / n_theirs),
                   quantity = "marginal means, variances and within-group covariances of two independent samples",
                   note = "100000 groups of simulate() against 20000 of the generator: four standard errors of the difference")
})

# ---- random-intercept latent transition model --------------------------------------
ri_covers <- "simulate.multilpa_ri_lta()"

test_that("a random-intercept transition model draws its chain and its person intercept", {
  panel <- utils::read.csv(reference_data("data/lta-random-intercept-a.csv"))
  items <- setdiff(names(panel), c("id", "time"))
  fit <- lta(panel, vars = items, id = "id", time = "time", n_profiles = 2, categorical = items,
             random_intercept = TRUE, n_starts = 1, seed = 1)
  coefficients <- as.data.frame(get_results(fit, "coefficients"))
  value <- \(name) coefficients$estimate[match(name, coefficients$parameter)]
  intercept <- \(state, item) value(sprintf("intercept.profile_%d.%s", state, item))
  loading <- \(item) value(sprintf("loading.%s", item))
  initial <- as.data.frame(get_results(fit, "initial"))
  transitions <- as.data.frame(get_results(fit, "transitions"))
  n_persons <- 100000L
  drawn <- simulate(fit, n = n_persons, seed = 41)
  drawn <- drawn[order(drawn$id, drawn$time), ]
  occasions <- sort(unique(drawn$time))
  first <- drawn[drawn$time == occasions[[1L]], ]
  expect_reference(as.vector(table(first$true_class)) / n_persons,
                   initial$probability[order(initial$profile)], reference = closed_form,
                   covers = ri_covers, tolerance = 4 * se_share(initial$probability, n_persons),
                   quantity = "shares of the initial states among 100000 drawn persons")
  from <- drawn$true_class[drawn$time != occasions[[length(occasions)]]]
  to <- drawn$true_class[drawn$time != occasions[[1L]]]
  moved <- prop.table(table(from, to), 1L)
  expect_reference(as.vector(moved[cbind(transitions$from, transitions$to)]),
                   transitions$probability, reference = closed_form, covers = ri_covers,
                   key = sprintf("%d to %d", transitions$from, transitions$to),
                   tolerance = 4 * se_share(transitions$probability, min(table(from))),
                   quantity = "transition proportions between consecutive occasions, 100000 persons")
  # P(u = 1 | state): the logistic of intercept + loading * eta, eta standard normal.
  marginal <- function(state, item) {
    stats::integrate(\(eta) stats::plogis(intercept(state, item) + loading(item) * eta) *
                       stats::dnorm(eta), -Inf, Inf, rel.tol = 1e-10)$value
  }
  cells <- expand.grid(state = 1:2, item = items, stringsAsFactors = FALSE)
  expect_reference(
    vapply(seq_len(nrow(cells)), \(i) mean(drawn[[cells$item[[i]]]][drawn$true_class == cells$state[[i]]] == 1),
           numeric(1)),
    vapply(seq_len(nrow(cells)), \(i) marginal(cells$state[[i]], cells$item[[i]]), numeric(1)),
    reference = "stats", covers = ri_covers, key = sprintf("%s, state %d", cells$item, cells$state),
    # A person's rows share the intercept: the persons, not the rows, are independent.
    tolerance = 4 * sqrt(0.25 / (n_persons * min(initial$prevalence))),
    quantity = "P(item = 1 | state), 400000 drawn rows",
    note = "stats::integrate() of the logistic response over the standard normal intercept")
  # The same person's answers at the first two occasions share the intercept:
  # P(u = 1 at both | states) is the integral of the product.
  second <- drawn[drawn$time == occasions[[2L]], ]
  stopifnot("the two occasions hold the same persons in the same order" = identical(first$id, second$id))
  pairs <- expand.grid(first = 1:2, second = 1:2, item = items, stringsAsFactors = FALSE)
  both <- function(a, b, item) {
    stats::integrate(\(eta) stats::plogis(intercept(a, item) + loading(item) * eta) *
                       stats::plogis(intercept(b, item) + loading(item) * eta) * stats::dnorm(eta),
                     -Inf, Inf, rel.tol = 1e-10)$value
  }
  in_pair <- \(i) first$true_class == pairs$first[[i]] & second$true_class == pairs$second[[i]]
  pair_n <- vapply(seq_len(nrow(pairs)), \(i) sum(in_pair(i)), numeric(1))
  expected <- vapply(seq_len(nrow(pairs)), \(i) both(pairs$first[[i]], pairs$second[[i]], pairs$item[[i]]),
                     numeric(1))
  expect_reference(
    vapply(seq_len(nrow(pairs)), \(i) mean(first[[pairs$item[[i]]]][in_pair(i)] == 1 &
                                             second[[pairs$item[[i]]]][in_pair(i)] == 1), numeric(1)),
    expected, reference = "stats", covers = ri_covers,
    key = sprintf("%s, states %d then %d", pairs$item, pairs$first, pairs$second),
    tolerance = 4 * se_share(expected, pair_n),
    quantity = "P(item = 1 at the first and at the second occasion | the two states), 100000 persons",
    note = "stats::integrate() of the product of the two logistic responses over the shared intercept")
  # Without the shared intercept the joint probability would be the product
  # of the two marginals: the draws are not that.
  independent <- vapply(seq_len(nrow(pairs)), \(i) {
    marginal(pairs$first[[i]], pairs$item[[i]]) * marginal(pairs$second[[i]], pairs$item[[i]])
  }, numeric(1))
  # The item with the largest loading shows it most.
  strongest <- items[[which.max(vapply(items, loading, numeric(1)))]]
  stayed <- which(pairs$first == pairs$second & pairs$item == strongest)
  expect_differs(
    vapply(stayed, \(i) mean(first[[pairs$item[[i]]]][in_pair(i)] == 1 &
                               second[[pairs$item[[i]]]][in_pair(i)] == 1), numeric(1)),
    independent[stayed], reference = "stats", covers = ri_covers,
    tolerance = 4 * se_share(expected[stayed], pair_n[stayed]),
    quantity = "P(item = 1 at both occasions | same state) against the product of the marginals",
    note = "a negative control: draws without a person intercept would agree with the product")
})
